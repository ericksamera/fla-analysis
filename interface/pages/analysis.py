import pandas as pd
import streamlit as st

from fla_pipeline.analysis.distance import (
    DistanceResult,
    compute_distances,
    perform_pcoa,
)
from fla_pipeline.analysis.fst_analysis import calculate_fst_per_marker
from fla_pipeline.analysis.hwe_analysis import compute_hwe_stats
from fla_pipeline.config import DistanceConfig
from fla_pipeline.export import EXPORTERS
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult
from interface.plotting.population_plots import plot_pcoa
from interface.session import project


def export_section(calls: list[Call]) -> None:
    name = st.selectbox("Choose export format", options=list(EXPORTERS))
    exporter = EXPORTERS[name]
    st.download_button(
        "Download Export",
        data=exporter.export(calls),
        file_name=exporter.filename,
        mime="text/csv",
    )


def fst_section(calls: list[Call]) -> None:
    fst_df = calculate_fst_per_marker(calls)
    with st.expander("FST per marker"):
        st.dataframe(fst_df, width="stretch")
        st.markdown("**Top divergent markers:**")
        st.write(fst_df[fst_df["FST"] > 0.15])


def distance_settings() -> DistanceConfig | None:
    saved_config = project().distance_config
    metrics = ["bruvo", "nei"]
    metric_index = (
        metrics.index(saved_config.metric) if saved_config.metric in metrics else None
    )
    with st.expander("Advanced Settings", expanded=False):
        if metric_index is None:
            st.info(
                f"Saved metric '{saved_config.metric}' is unavailable. Choose a supported metric."
            )
        metric = st.selectbox("Distance metric", options=metrics, index=metric_index)
        min_conf = st.slider(
            "Leave out calls below this confidence (all results and exports)",
            0.0,
            1.0,
            saved_config.min_confidence,
            step=0.05,
        )
        min_samples = st.slider(
            "Min sample count per marker",
            1,
            max(10, saved_config.min_sample_count),
            saved_config.min_sample_count,
        )
        debug_mode = st.checkbox("Enable debug logging", value=saved_config.debug_mode)
    if metric is None:
        return None
    return DistanceConfig.model_validate(
        {
            **saved_config.model_dump(),
            "metric": metric,
            "min_confidence": min_conf,
            "min_sample_count": min_samples,
            "debug_mode": debug_mode,
        }
    )


def hwe_section(calls: list[Call]) -> None:
    st.subheader("Hardy-Weinberg Equilibrium & Allele Summary")
    with st.expander("Per-marker allele frequencies and HWE test", expanded=False):
        for result in compute_hwe_stats(calls):
            st.markdown(f"**{result.marker}**")
            st.write(
                "Allele frequencies:",
                {str(a): f"{f:.2f}" for a, f in result.allele_frequencies.items()},
            )
            if result.p_value is None:
                st.write(result.message)
            else:
                st.write(f"Hardy-Weinberg p-value: `{round(result.p_value, 4)}`")


def current_distances(calls: list[Call]) -> DistanceResult:
    """Recalculate only when something the distances depend on has changed."""
    markers = {m.marker: m for m in project().markers}
    config = project().distance_config
    genotypes: dict[str, dict[str, GenotypeResult]] = {}
    for call in calls:
        # A sample without any usable call has no place in the plot.
        if call.alleles:
            genotypes.setdefault(call.sample_id, {})[call.marker] = call.result

    signature = repr(
        (
            config,
            sorted((name, m.repeat_unit) for name, m in markers.items()),
            [(c.sample_id, c.marker, c.alleles, c.result.confidence) for c in calls],
        )
    )
    saved = st.session_state.get("distances")
    if saved is None or saved[0] != signature:
        saved = (signature, compute_distances(genotypes, markers, config))
        st.session_state["distances"] = saved
    return saved[1]


def used_calls_notice(calls: list[Call], used: list[Call]) -> None:
    """Say which calls every result on this page is based on."""
    called = sum(bool(call.alleles) for call in calls)
    counted = sum(bool(call.alleles) for call in used)
    text = (
        f"Every result and export here uses the same {counted} of {len(calls)} calls."
    )
    if called > counted:
        limit = project().distance_config.min_confidence
        text += (
            f" {called - counted} left out because their confidence is below {limit:.2f}:"
            " review them to include them."
        )
    if len(calls) > called:
        text += f" {len(calls) - called} have no genotype."
    st.info(text)


def pcoa_section(matrix: pd.DataFrame) -> None:
    if len(matrix) < 2:
        st.info("PCoA needs at least two samples with genotype results.")
        return
    coords_array, _ = perform_pcoa(matrix)
    coords = pd.DataFrame(coords_array, columns=["PCoA1", "PCoA2"], index=matrix.index)
    metadata = {sid: project().samples[sid].metadata for sid in matrix.index}
    fields = {key for meta in metadata.values() for key in meta}
    color_by = st.selectbox(
        "Color PCoA by metadata field",
        options=["None", *sorted({"Population", "Sample Name"} | fields)],
    )
    fig = plot_pcoa(
        coords,
        metadata=metadata,
        color_by=color_by if color_by != "None" else None,
    )
    st.plotly_chart(fig, width="stretch")


def included_markers_section(included: list[str]) -> None:
    st.subheader("🧬 Included Markers")
    with st.expander("Marker filter results", expanded=False):
        excluded = sorted({m.marker for m in project().markers} - set(included))
        st.write(f"**Included markers ({len(included)}):** {', '.join(included)}")
        st.write(f"**Excluded markers ({len(excluded)}):** {', '.join(excluded)}")


def run() -> None:
    st.title("Population Structure Analysis")
    calls = project().calls()
    if not calls:
        st.info("No genotype results available. Please process samples first.")
        return

    config = distance_settings()
    if config is None:
        st.info("Choose a distance metric in Advanced Settings to continue.")
        return
    project().distance_config = config
    used = project().analysis_calls()
    used_calls_notice(calls, used)
    distances = current_distances(used)

    st.subheader("Export")
    export_section(used)
    with st.expander("Distance Matrix"):
        st.dataframe(distances.matrix, height=300, width="stretch")
    pcoa_section(distances.matrix)
    included_markers_section(distances.included_markers)
    hwe_section(used)
    fst_section(used)

    if config.debug_mode:
        with st.expander("📜 Debug Log"):
            st.text_area("Distance Log", "\n".join(distances.log), height=300)


run()

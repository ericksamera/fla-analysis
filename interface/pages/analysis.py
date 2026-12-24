import pandas as pd
import streamlit as st

from fla_pipeline.analysis.distance import DistanceCalculator
from fla_pipeline.analysis.fst_analysis import calculate_fst_per_marker
from fla_pipeline.analysis.hwe_analysis import compute_hwe_stats
from fla_pipeline.config import DistanceConfig
from fla_pipeline.export import get_exporter
from fla_pipeline.export.tables import build_genotype_results_df
from fla_pipeline.review import DEFAULT_REVIEW_THRESHOLD, needs_review
from interface.plotting.population_plots import plot_pcoa


def export_section(samples, genotype_df):
    format_option = st.selectbox("Choose export format", options=["GenAlEx"])
    metadata_by_uid = {
        sample.sample_uid: {
            "Sample Name": sample.name,
            "Population": sample.population,
        }
        for sample in samples.values()
    }
    exporter = get_exporter(format_option, metadata=metadata_by_uid)
    csv_data = exporter.export(genotype_df)
    st.download_button(
        "Download Export", data=csv_data, file_name=exporter.filename(), mime="text/csv"
    )


def fst_section(genotype_df):
    fst_df = calculate_fst_per_marker(genotype_df)
    with st.expander("FST stuff"):
        st.subheader("FST Per Marker")
        st.dataframe(fst_df, width="stretch")
        st.markdown("**Top divergent markers:**")
        st.write(fst_df[fst_df["FST"] > 0.15])


def distance_settings() -> DistanceConfig | None:
    saved_config = st.session_state.get("distance_config") or DistanceConfig()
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
            "Min genotype confidence", 0.0, 1.0, saved_config.min_confidence, step=0.05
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


def hwe_section(genotype_df, marker_configs):
    st.subheader("Hardy-Weinberg Equilibrium & Allele Summary")
    with st.expander("Per-marker allele frequencies and HWE test", expanded=False):
        for result in compute_hwe_stats(genotype_df, marker_configs):
            st.markdown(f"**{result['marker']}**")
            st.write(
                "Allele frequencies:",
                {a: f"{f:.2f}" for a, f in result["allele_frequencies"].items()},
            )

            if result["hwe_tested"]:
                st.write(f"Hardy-Weinberg p-value: `{result['p_value']}`")
            elif result["hwe_message"]:
                st.write(result["hwe_message"])


def update_distances(calculator: DistanceCalculator, config: DistanceConfig) -> None:
    """Recalculate only when something the distances depend on has changed."""
    signature = repr(
        (
            config.model_dump(),
            sorted((n, m.repeat_unit) for n, m in calculator.marker_configs.items()),
            [
                (sid, sorted((m, r.alleles, r.confidence) for m, r in results.items()))
                for sid, results in calculator.genotypes.items()
            ],
        )
    )
    state = st.session_state
    if state.get("distance_signature") != signature:
        state["distance_matrix"] = calculator.compute_matrix(config)
        state["distance_debug_log"] = calculator.get_debug_log()
        state["included_markers"] = calculator.get_included_markers()
        state["distance_signature"] = signature


def review_notice(samples) -> None:
    threshold = st.session_state.get("review_threshold", DEFAULT_REVIEW_THRESHOLD)
    to_review = sum(
        needs_review(result, threshold)
        for sample in samples.values()
        for result in sample.marker_results.values()
    )
    if to_review:
        st.info(
            f"{to_review} call{'s' if to_review > 1 else ''} still need review and "
            "may change these results."
        )


def pcoa_section(calculator: DistanceCalculator, matrix: pd.DataFrame) -> None:
    if len(matrix) < 2:
        st.info("PCoA needs at least two samples with genotype results.")
        return
    coords_array, _ = calculator.perform_pcoa(matrix)
    coords = pd.DataFrame(coords_array, columns=["PCoA1", "PCoA2"], index=matrix.index)
    fields = {key for meta in calculator.metadata.values() for key in meta}
    color_by = st.selectbox(
        "Color PCoA by metadata field",
        options=["None", *sorted({"Population", "Sample Name"} | fields)],
    )
    fig = plot_pcoa(
        coords,
        metadata=calculator.metadata,
        color_by=color_by if color_by != "None" else None,
    )
    st.plotly_chart(fig, width="stretch")


def included_markers_section(marker_configs) -> None:
    st.subheader("🧬 Included Markers")
    with st.expander("Marker filter results", expanded=False):
        included = st.session_state["included_markers"]
        excluded = sorted(set(marker_configs) - set(included))
        st.write(f"**Included markers ({len(included)}):** {', '.join(included)}")
        st.write(f"**Excluded markers ({len(excluded)}):** {', '.join(excluded)}")


def run():
    st.title("Population Structure Analysis")
    samples = {k: s for k, s in st.session_state.samples.items() if s.marker_results}
    if not samples:
        st.info("No genotype results available. Please process samples first.")
        return

    marker_configs = {m.marker: m for m in st.session_state.marker_list}
    populations = {s.sample_uid: s.population for s in samples.values()}
    genotype_df = build_genotype_results_df(samples)
    genotype_df["_Pop"] = genotype_df["sample_uid"].map(populations)

    config = distance_settings()
    if config is None:
        st.info("Choose a distance metric in Advanced Settings to continue.")
        return
    st.session_state["distance_config"] = config
    calculator = DistanceCalculator(
        {sid: s.marker_results for sid, s in samples.items()},
        marker_configs,
        sample_metadata={sid: s.metadata for sid, s in samples.items()},
    )
    update_distances(calculator, config)
    matrix = st.session_state["distance_matrix"]

    review_notice(samples)
    st.subheader("Export")
    export_section(samples, genotype_df)
    with st.expander("Distance Matrix"):
        st.dataframe(matrix, height=300, width="stretch")
    pcoa_section(calculator, matrix)
    included_markers_section(marker_configs)
    hwe_section(genotype_df, marker_configs)
    fst_section(genotype_df)

    if config.debug_mode:
        with st.expander("📜 Debug Log"):
            st.text_area(
                "Distance Log", st.session_state["distance_debug_log"], height=300
            )


run()

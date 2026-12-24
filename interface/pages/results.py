"""Population results. Everything here is based on the same set of calls."""

import pandas as pd
import streamlit as st

from fla_pipeline.analysis.distance import (
    DISTANCE_REGISTRY,
    DistanceResult,
    compute_distances,
    perform_pcoa,
)
from fla_pipeline.analysis.fst_analysis import calculate_fst_per_marker
from fla_pipeline.analysis.hwe_analysis import HweResult, compute_hwe_stats
from fla_pipeline.config import DistanceConfig
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult
from interface.components.files import export_dialog
from interface.plotting.population_plots import plot_pcoa
from interface.session import project


def distance_settings() -> DistanceConfig | None:
    saved = project().distance_config
    metrics = list(DISTANCE_REGISTRY)
    with st.popover("Settings", icon=":material/tune:"):
        metric = st.selectbox(
            "Distance measure",
            metrics,
            index=metrics.index(saved.metric) if saved.metric in metrics else None,
        )
        min_confidence = st.slider(
            "Leave out calls below this confidence (all results and exports)",
            0.0,
            1.0,
            saved.min_confidence,
            step=0.05,
        )
        min_samples = st.slider(
            "Leave a marker out of distances below this many samples",
            1,
            max(10, saved.min_sample_count),
            saved.min_sample_count,
        )
        debug_mode = st.checkbox("Log every comparison", value=saved.debug_mode)
    if metric is None:
        return None
    return DistanceConfig.model_validate(
        {
            **saved.model_dump(),
            "metric": metric,
            "min_confidence": min_confidence,
            "min_sample_count": min_samples,
            "debug_mode": debug_mode,
        }
    )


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


def used_calls_text(calls: list[Call], used: list[Call]) -> str:
    """Say which calls every result on this page is based on."""
    called = sum(bool(call.alleles) for call in calls)
    counted = sum(bool(call.alleles) for call in used)
    text = f"Every result and export uses the same {counted} of {len(calls)} calls."
    if called > counted:
        limit = project().distance_config.min_confidence
        text += (
            f" {called - counted} left out because their confidence is below "
            f"{limit:.2f}; review them to include them."
        )
    if len(calls) > called:
        text += f" {len(calls) - called} have no genotype."
    return text


def pcoa_section(matrix: pd.DataFrame) -> None:
    if len(matrix) < 2:
        st.info("This plot needs at least two samples with genotypes.")
        return
    coordinates, _ = perform_pcoa(matrix)
    samples = project().samples
    coords = pd.DataFrame(coordinates, columns=["PCoA1", "PCoA2"], index=matrix.index)
    metadata = {
        sid: {
            **samples[sid].metadata,
            "Sample Name": samples[sid].name,
            "Population": samples[sid].population,
        }
        for sid in matrix.index
    }
    st.plotly_chart(plot_pcoa(coords, metadata, "Population"), width="stretch")


def marker_table(calls: list[Call], tests: list[HweResult]) -> pd.DataFrame:
    fst = calculate_fst_per_marker(calls).set_index("Marker")
    counts = pd.Series([c.marker for c in calls if c.alleles]).value_counts()
    return pd.DataFrame(
        [
            {
                "Marker": test.marker,
                "Alleles": len(test.allele_frequencies),
                "Called": int(counts[test.marker]),
                "Expected het.": fst.at[test.marker, "HT"],
                "FST": fst.at[test.marker, "FST"],
                "HWE p": test.p_value,
            }
            for test in tests
        ]
    )


def markers_section(calls: list[Call]) -> None:
    tests = compute_hwe_stats(calls)
    if not tests:
        st.info("These need diploid genotypes.")
        return
    number = st.column_config.NumberColumn
    st.dataframe(
        marker_table(calls, tests),
        hide_index=True,
        column_config={
            "Expected het.": number(format="%.2f"),
            "FST": number(format="%.2f"),
            "HWE p": number(
                format="%.4f",
                help="Empty unless a marker has exactly two alleles and enough samples.",
            ),
        },
    )
    chosen = st.selectbox("Allele frequencies", [t.marker for t in tests])
    test = next(t for t in tests if t.marker == chosen)
    st.dataframe(
        pd.DataFrame(
            sorted(test.allele_frequencies.items()), columns=["Allele", "Frequency"]
        ),
        hide_index=True,
        column_config={
            "Frequency": st.column_config.ProgressColumn(
                format="%.2f", min_value=0, max_value=1
            )
        },
    )


def run() -> None:
    calls = project().calls()
    if not calls:
        st.info("No genotypes yet. Select a range in a trace to make a marker first.")
        return
    title, tools = st.columns([4, 3], vertical_alignment="center")
    title.subheader("Results")
    with tools, st.container(horizontal=True, horizontal_alignment="right"):
        config = distance_settings()
        if st.button("Export", icon=":material/download:"):
            export_dialog()
    if config is None:
        st.info("The saved distance measure is not available. Choose one in Settings.")
        return
    project().distance_config = config
    used = project().analysis_calls()
    st.caption(used_calls_text(calls, used))

    distances = current_distances(used)
    left, right = st.columns(2, gap="medium")
    with left:
        st.markdown("**Genetic distance between samples (PCoA)**")
        pcoa_section(distances.matrix)
    with right:
        st.markdown("**Markers**")
        markers_section(used)
    excluded = {m.marker for m in project().markers} - set(distances.included_markers)
    if excluded:
        st.caption(f"Not used for distances: {', '.join(sorted(excluded))}.")
    with st.expander("Distance matrix"):
        st.dataframe(distances.matrix, height=300)
    if config.debug_mode:
        with st.expander("Distance log"):
            st.text_area("Log", "\n".join(distances.log), height=300)


run()

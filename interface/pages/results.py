"""Population results. Everything here is based on the same set of calls."""

import numpy as np
import pandas as pd
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from fla_pipeline.analysis.allele_counts import (
    count_alleles,
    population_names,
)
from fla_pipeline.analysis.distance import (
    Distances,
    is_usable,
    population_distances,
    sample_distances,
)
from fla_pipeline.analysis.shared_peaks import most_alike, presence_table, shared_peaks
from fla_pipeline.config.distance_config import SampleMetric
from fla_pipeline.models.call import Call
from interface.components.cite import cite_dialog, shown, start_over
from interface.components.closeness import (
    TREE,
    choose_metric,
    map_or_tree,
    named,
    show_closeness,
    tree_method,
)
from interface.components.known_samples import left_out_text
from interface.components.marker_check import markers_note
from interface.components.marker_results import marker_tab
from interface.components.matches import matches_popup
from interface.components.population_results import (
    METRICS,
    one_population,
    population_tab,
)
from interface.session import project, sample_labels, worked_out

SAMPLES, POPULATIONS = "Samples", "Populations"
SAMPLE_METRICS: dict[SampleMetric, str] = {
    "bruvo": "Bruvo",
    "shared_alleles": "Shared alleles",
}
SAMPLE_HELP = (
    "Bruvo counts how many repeats apart alleles are. Shared alleles only asks whether "
    "they are the same."
)
MAP_TAB, POPULATION_TAB, MARKER_TAB = "Map and tree", "Populations", "Markers"
PEAK_TAB = "Shared peaks"


def settings() -> None:
    config = project().distance_config
    with st.popover("Settings", icon=":material/tune:"):
        config.min_confidence = st.slider(
            "Leave out calls below this confidence (all results and exports)",
            0.0,
            1.0,
            config.min_confidence,
            step=0.05,
            key="min_confidence",
        )
        config.min_sample_count = st.slider(
            "Leave a marker out of distances between samples below this many samples",
            1,
            max(10, config.min_sample_count),
            config.min_sample_count,
            key="min_sample_count",
        )
        if project().pools:
            config.min_marker_share = st.slider(
                "Leave a sample out of the map and tree below this share of markers",
                0.0,
                1.0,
                config.min_marker_share,
                step=0.05,
                key="min_marker_share",
            )


def used_calls(calls: list[Call], used: list[Call]) -> None:
    """Say which calls every result on this page is based on."""
    called = sum(bool(call.alleles) for call in calls)
    counted = sum(bool(call.alleles) for call in used)
    st.caption(f"{counted} of {len(calls)} calls used.", width="content")
    reasons = []
    if called > counted:
        limit = project().distance_config.min_confidence
        reasons.append(
            f"{called - counted} with a confidence below {limit:.2f}. Review them to "
            "include them."
        )
    if len(calls) > called:
        reasons.append(f"{len(calls) - called} without a genotype.")
    if samples := left_out_text():
        reasons.append(f"All calls of {samples}.")
    if not reasons:
        return
    with st.popover("What was left out", type="tertiary"):
        st.markdown("\n".join(f"- {reason}" for reason in reasons))
        text = "Every result and export uses the same calls."
        if project().pools:
            text += " Files of one sample from different pools count as one sample."
        st.caption(text)


def closeness_controls() -> tuple[str, str]:
    with st.container(horizontal=True, vertical_alignment="center", gap="xsmall"):
        view = map_or_tree("genotypes")
        between = st.segmented_control(
            "Between",
            [SAMPLES, POPULATIONS],
            default=SAMPLES,
            required=True,
            key="between",
            persist_state="session",
            label_visibility="collapsed",
        )
        if between == POPULATIONS:
            choose_metric("map", METRICS, "population_metric")
        else:
            choose_metric("map", SAMPLE_METRICS, "metric")
        if view == TREE:
            tree_method("genotypes")
    return view, between or SAMPLES


def closeness(calls: list[Call]) -> None:
    """The map or tree, below its controls."""
    closeness_section(calls, *closeness_controls())


def closeness_section(calls: list[Call], view: str, between: str) -> None:
    config = project().distance_config
    if between == POPULATIONS:
        if len(population_names(calls)) < 2:
            one_population()
            return
        shown(config.population_metric)
        distances = population_distances(calls, config.population_metric)
        show_closeness(distances, view, "populations")
        return
    shown(config.metric)
    distances = distances_between_samples(calls)
    show_closeness(distances, view, "samples", calls)
    excluded = {call.marker for call in calls} - set(distances.markers)
    if excluded:
        st.caption(f"Not used for distances: {', '.join(sorted(excluded))}.")
    if distances.left_out:
        names = ", ".join(sample_labels(distances.left_out).values())
        st.caption(
            f"Left out here for having less than {config.min_marker_share:.0%} of the "
            f"markers: {names}."
        )
    with st.expander("Table of distances"):
        st.caption(SAMPLE_HELP)
        table = named(distances.matrix, sample_labels(distances.names))
        st.dataframe(table.round(3), height=300)


def distances_between_samples(calls: list[Call]) -> Distances:
    markers, config = project().markers, project().distance_config
    # Without pools, every sample was tested for every marker.
    min_share = config.min_marker_share if project().pools else 0
    depends_on = (
        config,
        min_share,
        [(m.marker, m.repeat_unit) for m in markers],
        [(c.sample_id, c.marker, c.alleles) for c in calls],
    )
    return worked_out(
        "sample_distances",
        depends_on,
        lambda: sample_distances(calls, markers, config, min_share),
    )


def shared_peaks_section(calls: list[Call]) -> None:
    """For markers read as a peak list, which can't be used in the other results."""
    names = ", ".join(dict.fromkeys(call.marker for call in calls))
    usable = [c for c in calls if is_usable(c.result, project().distance_config)]
    shown("shared_peaks")
    shares = shared_peaks(presence_table(usable))
    st.markdown(f"**Samples by shared peaks** · {names}")
    with st.container(horizontal=True, vertical_alignment="center", gap="xsmall"):
        view = map_or_tree("peaks")
        if view == TREE:
            tree_method("peaks")
    # Pairs with nothing to compare are placed at the maximum distance.
    matrix = 1 - shares.fillna(0.0).to_numpy()
    np.fill_diagonal(matrix, 0)
    distances = Distances(list(shares.index), [], lambda weights: matrix)
    left, right = st.columns([3, 2], gap="medium")
    with left:
        show_closeness(distances, view, "peaks", usable, resample=False)
    with right:
        st.caption(
            "Samples that share more of their peaks are closer together. Peak lists "
            "do not say how many copies there are, so they are left out of every "
            "other result and of the exports for other programs."
        )
        labels = sample_labels(list(shares.index))
        st.markdown("Most alike")
        st.dataframe(
            pd.DataFrame(
                [
                    {"Samples": f"{labels[a]} and {labels[b]}", "Shared": share * 100}
                    for a, b, share in most_alike(shares)
                ],
                columns=["Samples", "Shared"],
            ),
            hide_index=True,
            column_config={"Shared": st.column_config.NumberColumn(format="%.0f%%")},
        )


def run() -> None:
    start_over()
    calls = project().calls_read_as("genotype")
    peak_lists = project().calls_read_as("peaks")
    if not calls and not peak_lists:
        if any(not m.in_results for m in project().markers):
            markers_note()
        else:
            st.info(
                "No genotypes yet. Select a range in a trace to make a marker first."
            )
        return
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader("Results", width="content")
        summary = st.container(
            horizontal=True, vertical_alignment="center", width="stretch"
        )
        settings()
        if st.button("Cite", icon=":material/format_quote:"):
            st.session_state["cite"] = True
    markers_note()
    used = project().analysis_calls() if calls else []
    if calls:
        with summary:
            used_calls(calls, used)
            matches_popup(used)
    counts = count_alleles(used)
    if calls and not counts:
        st.info("No call can be used yet. Review the doubtful ones to include them.")
    names = [MAP_TAB, POPULATION_TAB, MARKER_TAB] if counts else []
    if peak_lists:
        names.append(PEAK_TAB)
    # All of them are drawn, so that changing tabs takes no time and Cite has them all.
    for name, tab in results_tabs(names):
        with tab:
            if name == MAP_TAB:
                closeness(used)
            elif name == POPULATION_TAB:
                population_tab(used, counts)
            elif name == MARKER_TAB:
                marker_tab(used, counts, population_names(used))
            else:
                shared_peaks_section(peak_lists)
    # Last, when it is known what the page shows.
    if st.session_state.pop("cite", False):
        cite_dialog()


def results_tabs(names: list[str]) -> list[tuple[str, DeltaGenerator]]:
    """A tab for each name. The one that was open is open again after another page."""
    if len(names) < 2:
        return [(name, st.container()) for name in names]

    def remember() -> None:
        st.session_state["results_open"] = st.session_state["results_tabs"]

    if st.session_state.get("results_tabs") not in names:
        last = st.session_state.get("results_open")
        st.session_state["results_tabs"] = last if last in names else names[0]
    return list(zip(names, st.tabs(names, key="results_tabs", on_change=remember)))


run()

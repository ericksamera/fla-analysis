"""Population results. Everything here is based on the same set of calls."""

from typing import Any, TypeVar

import numpy as np
import pandas as pd
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from fla_pipeline.analysis.allele_counts import (
    AlleleCounts,
    count_alleles,
    population_names,
)
from fla_pipeline.analysis.distance import (
    Distances,
    is_usable,
    population_distances,
    sample_distances,
)
from fla_pipeline.analysis.diversity import diversity, heterozygosity
from fla_pipeline.analysis.fst_analysis import fst
from fla_pipeline.analysis.hwe_analysis import MIN_SAMPLES, HweTest, hwe_tests
from fla_pipeline.analysis.shared_peaks import most_alike, presence_table, shared_peaks
from fla_pipeline.config import DistanceConfig
from fla_pipeline.config.distance_config import PopulationMetric, SampleMetric
from fla_pipeline.models.call import Call
from interface.colors import dark_mode
from interface.components.cite import cite_dialog, shown, start_over
from interface.components.closeness import (
    TREE,
    chosen_view,
    map_or_tree,
    named,
    show_closeness,
    tools_at_right,
    tree_method,
)
from interface.components.known_samples import left_out_text
from interface.components.marker_check import markers_note
from interface.components.matches import matches_popup
from interface.plotting.population_plots import marker_styles, with_symbol
from interface.session import project, sample_labels, worked_out

SAMPLES, POPULATIONS = "Samples", "Populations"
SAMPLE_METRICS: dict[SampleMetric, str] = {
    "bruvo": "Bruvo",
    "shared_alleles": "Shared alleles",
}
POPULATION_METRICS: dict[PopulationMetric, str] = {
    "nei_1983": "Nei (1983)",
    "nei_1972": "Nei (1972)",
    "fst": "FST",
}
SAMPLE_HELP = (
    "Bruvo counts how many repeats apart alleles are. Shared alleles only asks whether "
    "they are the same."
)
POPULATION_HELP = (
    "Nei (1983) usually finds the right branches with microsatellites. Nei (1972) is "
    "the standard distance, which grows with time. FST is the share of variety that "
    "lies between two populations."
)
UNLIKELY = 0.05
NONE = "–"
Name = TypeVar("Name", bound=str)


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


def choose_metric(names: dict[Name, str], current: Name) -> Name:
    options = list(names)
    return st.selectbox(
        "Distance",
        options,
        index=options.index(current),
        format_func=lambda name: names[name],
        width=145,
        # Without a key, the control would restart whenever the choice is stored.
        key="distance_" + "_".join(options),
        label_visibility="collapsed",
    )


def closeness_controls(config: DistanceConfig) -> tuple[str, str, DeltaGenerator]:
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
            config.population_metric = choose_metric(
                POPULATION_METRICS, config.population_metric
            )
        else:
            config.metric = choose_metric(SAMPLE_METRICS, config.metric)
        if view == TREE:
            tree_method("genotypes")
        tools = tools_at_right()
    return view, between or SAMPLES, tools


def closeness(calls: list[Call]) -> None:
    """The map or tree, below its controls."""
    closeness_section(calls, *closeness_controls(project().distance_config))


def closeness_section(
    calls: list[Call], view: str, between: str, tools: DeltaGenerator
) -> None:
    config = project().distance_config
    if between == POPULATIONS:
        populations = population_names(calls)
        if len(populations) < 2:
            st.info("All samples are in one population.")
            st.page_link(
                "interface/pages/samples.py", label="Name populations in Samples"
            )
            return
        shown(config.population_metric)
        distances = population_distances(calls, config.population_metric)
        show_closeness(distances, view, "populations", tools, of_samples=False)
        table = distances.matrix
    else:
        shown(config.metric)
        distances = distances_between_samples(calls)
        show_closeness(distances, view, "samples", tools)
        table = named(distances.matrix, sample_labels(distances.names))
        excluded = {call.marker for call in calls} - set(distances.markers)
        if excluded:
            st.caption(f"Not used for distances: {', '.join(sorted(excluded))}.")
        if distances.left_out:
            names = ", ".join(sample_labels(distances.left_out).values())
            st.caption(
                f"Left out here for having less than {config.min_marker_share:.0%} of "
                f"the markers: {names}."
            )
    with st.expander("Table of distances"):
        st.caption(POPULATION_HELP if between == POPULATIONS else SAMPLE_HELP)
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


def number(value: Any, digits: int = 2) -> str:
    return NONE if value is None or np.isnan(value) else f"{value:.{digits}f}"


def diversity_section(calls: list[Call]) -> None:
    st.markdown("**Diversity in each population**")
    result = diversity(calls)
    shown("expected")
    shown("richness")
    digits = {
        "Samples": 0,
        "Alleles per marker": 1,
        "Allelic richness": 1,
        "Alleles found only here": 0,
    }
    table = result.table.T.astype(float)
    st.dataframe(
        pd.DataFrame(
            {
                population: [
                    number(value, digits.get(str(row), 2))
                    for row, value in zip(
                        table.index, map(float, table[population].to_numpy())
                    )
                ]
                for population in table
            },
            index=table.index,
        ),
        column_config=population_columns(list(map(str, table))),
    )
    st.caption(
        "Averages over markers. Allelic richness is the number of alleles expected in "
        f"{result.richness_copies} allele copies from each population, so populations "
        "of different sizes can be compared. An FIS above 0 means fewer heterozygotes "
        "than expected."
    )


def hwe_section(calls: list[Call]) -> None:
    st.markdown("**Hardy-Weinberg, exact test**")
    depends_on = [(c.marker, c.population, c.alleles) for c in calls]
    tests = worked_out("hwe", depends_on, lambda: hwe_tests(calls))
    corrected = hwe_table(tests)
    if corrected.isna().to_numpy().all():
        st.info(
            f"This needs a marker with two or more alleles and {MIN_SAMPLES} or more "
            "samples in a population."
        )
        return
    shown("hwe")
    shown("holm")
    styled = corrected.style.format(lambda p: number(p, 3)).map(
        lambda p: "background-color: #fdecd0; color: #7a3d00" if p < UNLIKELY else ""
    )
    st.dataframe(styled, column_config=population_columns(list(map(str, corrected))))
    count = int(corrected.notna().to_numpy().sum())
    populations = {t.population for t in tests}
    small = {t.population for t in tests if t.samples < 20}
    text = (
        f"p-values, corrected for {count} test{'' if count == 1 else 's'}. Orange "
        f"means the genotypes don't fit what is expected. {NONE} means one allele or "
        f"fewer than {MIN_SAMPLES} samples."
    )
    if small:
        which = "every population" if small == populations else ", ".join(sorted(small))
        text += (
            " With fewer than 20 samples, a real problem can go unnoticed. That goes "
            f"for {which} here."
        )
    st.caption(text)


def hwe_table(tests: list[HweTest]) -> pd.DataFrame:
    return pd.DataFrame(
        {
            population: {
                t.marker: np.nan if t.corrected is None else t.corrected
                for t in tests
                if t.population == population
            }
            for population in sorted({t.population for t in tests})
        }
    )


def average(values: np.ndarray) -> float | None:
    known = values[~np.isnan(values)]
    return float(known.mean()) if len(known) else None


def markers_section(counts: list[AlleleCounts]) -> None:
    st.markdown("**Markers**")
    rows = []
    for marker in counts:
        found, expected = heterozygosity(marker)
        rows.append(
            {
                "Marker": marker.marker,
                "Alleles": len(marker.alleles),
                "Called": int(marker.samples.sum()),
                "Heterozygotes found": average(found),
                "Expected": average(expected),
                "FST": fst([marker]),
            }
        )
    two = st.column_config.NumberColumn(format="%.2f")
    st.dataframe(
        pd.DataFrame(rows),
        hide_index=True,
        column_config={"Heterozygotes found": two, "Expected": two, "FST": two},
    )
    overall = fst(counts)
    if overall is not None:
        shown("fst")
        st.caption(
            f"FST over all markers: {overall:.3f} (Weir and Cockerham). 0 means "
            "the populations don't differ."
        )


def frequencies_section(counts: list[AlleleCounts], populations: list[str]) -> None:
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Allele frequencies**", width="stretch")
        chosen = st.selectbox(
            "Marker",
            [m.marker for m in counts],
            key="frequencies_of",
            width=150,
            label_visibility="collapsed",
        )
    marker = next((m for m in counts if m.marker == chosen), counts[0])
    styles = marker_styles(populations, dark_mode())
    st.dataframe(
        pd.DataFrame(
            marker.frequencies.T,
            index=pd.Index(marker.alleles, name="Allele"),
            columns=populations,
        ),
        column_config={
            name: st.column_config.ProgressColumn(
                with_symbol(name, populations),
                format="%.2f",
                min_value=0,
                max_value=1,
                color=styles[name]["color"],
            )
            for name in populations
        },
    )


def population_columns(populations: list[str]) -> dict[str, Any]:
    return {
        name: st.column_config.Column(with_symbol(name, populations), alignment="right")
        for name in populations
    }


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
        tools = tools_at_right()
    # Pairs with nothing to compare are placed at the maximum distance.
    matrix = 1 - shares.fillna(0.0).to_numpy()
    np.fill_diagonal(matrix, 0)
    distances = Distances(list(shares.index), [], lambda weights: matrix)
    left, right = st.columns([3, 2], gap="medium")
    with left:
        show_closeness(distances, view, "peaks", tools, resample=False)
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
    if calls:
        used = project().analysis_calls()
        with summary:
            used_calls(calls, used)
            matches_popup(used)
        genotype_results(used)
    if peak_lists:
        shared_peaks_section(peak_lists)
    # Last, when it is known what the page shows.
    if st.session_state.pop("cite", False):
        cite_dialog()


def genotype_results(used: list[Call]) -> None:
    counts = count_alleles(used)
    if not counts:
        st.info("No call can be used yet. Review the doubtful ones to include them.")
        return
    populations = population_names(used)
    if chosen_view("genotypes") == TREE:  # needs the whole width
        closeness(used)
        left, right = st.columns(2, gap="medium")
        with left:
            markers_section(counts)
            frequencies_section(counts, populations)
        with right:
            diversity_section(used)
            hwe_section(used)
        return
    left, right = st.columns(2, gap="medium")
    with left:
        closeness(used)
        markers_section(counts)
    with right:
        diversity_section(used)
        frequencies_section(counts, populations)
        hwe_section(used)


run()

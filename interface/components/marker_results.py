"""Results for each marker, and the allele frequencies of the one that is chosen."""

from typing import Any

import numpy as np
import pandas as pd
import streamlit as st

from fla_pipeline.analysis.allele_counts import AlleleCounts
from fla_pipeline.analysis.diversity import heterozygosity
from fla_pipeline.analysis.fst_analysis import fst
from fla_pipeline.analysis.hwe_analysis import MIN_SAMPLES, HweTest, hwe_tests
from fla_pipeline.models.call import Call
from interface.colors import dark_mode
from interface.components.cite import shown
from interface.components.population_results import NONE, number
from interface.plotting.population_plots import marker_styles, with_symbol
from interface.session import worked_out

UNLIKELY = 0.05
ORANGE = "background-color: #fdecd0; color: #7a3d00"
CHOSEN = "background-color: rgba(214, 54, 54, 0.16)"
TABLE = "marker_results"
HWE = "Hardy-Weinberg, p"


def marker_tab(
    calls: list[Call], counts: list[AlleleCounts], populations: list[str]
) -> None:
    depends_on = [(c.marker, c.population, c.alleles) for c in calls]
    tests = worked_out("hwe", depends_on, lambda: hwe_tests(calls))
    chosen = chosen_marker(counts)
    with st.container(key="beside-markers"):
        left, right = st.columns(2, gap="medium")
    with left:
        markers_section(counts, populations, tests, chosen)
    with right:
        frequencies_section(chosen, populations)


def chosen_marker(counts: list[AlleleCounts]) -> AlleleCounts:
    """The last one that was clicked. At first, the one that differs the most."""
    name = st.session_state.get("results_marker", "")
    known = {marker.marker: marker for marker in counts}
    return known.get(name) or max(counts, key=lambda marker: fst([marker]) or 0)


def markers_section(
    counts: list[AlleleCounts],
    populations: list[str],
    tests: list[HweTest],
    chosen: AlleleCounts,
) -> None:
    table = marker_table(counts, populations, tests)
    unlikely = {
        (test.marker, with_symbol(test.population, populations))
        for test in tests
        if test.corrected is not None and test.corrected < UNLIKELY
    }

    def choose() -> None:
        cells = st.session_state[TABLE]["selection"]["cells"]
        if cells:
            st.session_state["results_marker"] = counts[cells[0][0]].marker

    right: dict[Any, Any] = {
        i: st.column_config.Column(alignment="right")
        for i in range(2, len(table.columns) + 1)  # 0 is the index, 1 the name
    }
    st.dataframe(
        table.style.apply(
            lambda row: row_style(row, chosen.marker, unlikely), axis="columns"
        ),
        hide_index=True,
        column_config=right,
        key=TABLE,
        on_select=choose,
        selection_mode="single-cell",
    )
    shown("expected")
    text = "Click a marker to see its alleles. Found and expected are heterozygotes"
    st.caption(
        f"{text}, averaged over the populations."
        if len(populations) > 1
        else f"{text}."
    )
    if any(test.corrected is not None for test in tests):
        shown("hwe")
        shown("holm")
    st.caption(about_hwe(tests))


def marker_table(
    counts: list[AlleleCounts], populations: list[str], tests: list[HweTest]
) -> pd.DataFrame:
    """A row for each marker. The tests share one heading over the populations."""
    p_values = {(t.marker, t.population): t.corrected for t in tests}
    several = len(populations) > 1
    rows = []
    for marker in counts:
        found, expected = heterozygosity(marker)
        row = {
            ("", "Marker"): marker.marker,
            ("", "Alleles"): str(len(marker.alleles)),
            ("", "Called"): str(int(marker.samples.sum())),
            ("", "Found"): number(average(found)),
            ("", "Expected"): number(average(expected)),
        }
        if several:
            row["", "FST"] = number(fst([marker]))
        for name in populations:
            row[HWE, with_symbol(name, populations)] = number(
                p_values.get((marker.marker, name)), 3
            )
        rows.append(row)
    table = pd.DataFrame(rows)
    table.columns = pd.MultiIndex.from_tuples(list(rows[0]))
    return table


def row_style(row: Any, chosen: str, unlikely: set[tuple[str, str]]) -> list[str]:
    """The chosen marker in red, and genotypes that don't fit in orange."""
    name = row["", "Marker"]
    color = CHOSEN if name == chosen else ""
    return [
        ORANGE if heading == HWE and (name, column) in unlikely else color
        for heading, column in row.index
    ]


def about_hwe(tests: list[HweTest]) -> str:
    count = sum(test.corrected is not None for test in tests)
    if not count:
        return (
            "The Hardy-Weinberg test needs a marker with two or more alleles and "
            f"{MIN_SAMPLES} or more samples in a population."
        )
    populations = {t.population for t in tests}
    small = {t.population for t in tests if t.samples < 20}
    text = (
        "Hardy-Weinberg shows p-values of exact tests, corrected for "
        f"{count} test{'' if count == 1 else 's'}. Orange means the genotypes don't "
        f"fit what is expected. {NONE} means one allele or fewer than {MIN_SAMPLES} "
        "samples."
    )
    if small:
        which = "every population" if small == populations else ", ".join(sorted(small))
        text += (
            " With fewer than 20 samples, a real problem can go unnoticed. That goes "
            f"for {which} here."
        )
    return text


def average(values: np.ndarray) -> float | None:
    known = values[~np.isnan(values)]
    return float(known.mean()) if len(known) else None


def frequencies_section(marker: AlleleCounts, populations: list[str]) -> None:
    st.markdown(f"**{marker.marker}: allele frequencies**")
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
    samples = zip(populations, marker.samples.astype(int))
    st.caption(f"Samples: {', '.join(f'{name} {count}' for name, count in samples)}.")

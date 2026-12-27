"""Repeats, controls and blanks: setting them, and what they show."""

from typing import Any

import pandas as pd
import streamlit as st

from fla_pipeline.models.call import genotype_text
from fla_pipeline.models.sample import BLANK, CONTROL
from fla_pipeline.repeats import (
    Comparison,
    agreement,
    compare_controls,
    compare_repeats,
    likely_sources,
    role_text,
)
from fla_pipeline.review import needs_review
from interface.colors import dark_mode
from interface.plotting.compare_plot import plot_compared
from interface.session import (
    note_change,
    open_traces,
    project,
    review_threshold,
    sample_labels,
)

GOOD_STYLE = "color: #16a34a; font-weight: 600"
BAD_STYLE = "color: #d97706; font-weight: 600"


def known_samples_section() -> None:
    samples = project().samples
    markers = [m.marker for m in project().markers]
    repeats = compare_repeats(samples, markers)
    controls = compare_controls(samples, markers)
    blanks = [sample_id for sample_id, s in samples.items() if s.kind == BLANK]
    if not markers or not (repeats or controls or blanks):
        return
    st.subheader("Repeats and controls")
    left, right = st.columns(2, gap="medium")
    with left:
        repeats_table(repeats)
    with right:
        controls_table(controls, blanks)


# --- Repeats ---


def repeats_table(repeats: list[Comparison]) -> None:
    st.markdown("**Repeated samples**")
    if not repeats:
        st.caption("None yet. Say which samples are repeats in Edit samples.")
        return
    samples = project().samples
    labels = sample_labels(samples)
    rows = [
        {
            "Sample": labels[r.against],
            "Repeat": labels[r.sample_id],
            "Result": result_text(r, "Same"),
            "Difference": differences_text(r, "{first} and {second}"),
        }
        for r in repeats
    ]
    event = st.dataframe(
        colored(rows, "Same"),
        hide_index=True,
        key="repeats",
        on_select="rerun",
        selection_mode="single-row",
    )
    found = agreement(samples)
    if found.compared:
        st.markdown(
            f"**{found.different} of {found.compared} alleles differ, "
            f"{found.different / found.compared:.0%}.**"
        )
        st.caption(
            "Counted from clear automatic calls, before any review. With this many "
            f"repeats, the true share could be anywhere from {found.low:.0%} to "
            f"{found.high:.0%}."
        )
    chosen = event["selection"]["rows"]
    if chosen:
        compare_traces(repeats[chosen[0]])
    else:
        st.caption("Select a row to compare the traces.")


def compare_traces(repeat: Comparison) -> None:
    samples = project().samples
    labels = sample_labels(samples)
    differing = [d.marker for d in repeat.differences]
    others = [m.marker for m in project().markers if m.marker not in differing]
    name = st.selectbox(
        "Marker", [*differing, *others], key=f"compare_{repeat.sample_id}"
    )
    marker = next(m for m in project().markers if m.marker == name)
    pair = [repeat.against, repeat.sample_id]
    titles = []
    for sample_id in pair:
        result = (samples[sample_id].marker_results or {}).get(name)
        titles.append(
            f"{labels[sample_id]}: "
            f"{genotype_text(result.alleles) if result else 'not called'}"
        )
    st.plotly_chart(
        plot_compared(
            [samples[s] for s in pair], titles, marker, project().config, dark_mode()
        ),
        config={"displayModeBar": False},
        key=f"compared_{repeat.sample_id}_{name}",
    )
    with st.container(horizontal=True):
        for sample_id in pair:
            if st.button(f"Open {labels[sample_id]}", key=f"open_{sample_id}"):
                open_traces(sample_id, name)
                st.rerun()


# --- Controls and blanks ---


def controls_table(controls: list[Comparison], blanks: list[str]) -> None:
    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Controls and blanks**", width="stretch")
        if controls and st.button("Set control genotypes...", icon=":material/edit:"):
            expected_dialog()
    if not controls and not blanks:
        st.caption("None yet. Say which samples are controls in Edit samples.")
        return
    samples = project().samples
    labels = sample_labels(samples)
    rows, ids, first = [], [], []
    for control in controls:
        text = differences_text(control, "expected {first}, found {second}")
        rows.append(
            {
                "Sample": labels[control.sample_id],
                "Kind": CONTROL,
                "Result": (
                    result_text(control, "As expected")
                    if samples[control.sample_id].expected
                    else "No genotypes set"
                ),
                "Difference": text,
            }
        )
        ids.append(control.sample_id)
        first.append(control.differences[0].marker if control.differences else None)
    for sample_id in blanks:
        peaks = markers_with_peaks(sample_id)
        rows.append(
            {
                "Sample": labels[sample_id],
                "Kind": BLANK,
                "Result": "Peaks found" if peaks else "Empty",
                "Difference": ", ".join(peaks) + sources_text(sample_id, labels),
            }
        )
        ids.append(sample_id)
        first.append(peaks[0] if peaks else None)

    def open_row() -> None:
        cells = st.session_state["controls"]["selection"]["cells"]
        if cells:
            open_traces(ids[cells[0][0]], first[cells[0][0]])

    st.dataframe(
        colored(rows, "As expected", "Empty", "No genotypes set"),
        hide_index=True,
        key="controls",
        on_select=open_row,
        selection_mode="single-cell",
    )
    st.caption("Select a sample to see its traces.")


def sources_text(blank_id: str, labels: dict[str, str]) -> str:
    sources = likely_sources(blank_id, project().samples)
    if not sources:
        return ""
    names = " and ".join(labels[sample_id] for sample_id in sources)
    return f"; same peaks as {names}, in a well next to it"


def markers_with_peaks(sample_id: str) -> list[str]:
    """Markers with peaks in a blank, except those a person has ruled out."""
    results = project().samples[sample_id].marker_results or {}
    return [
        m.marker
        for m in project().markers
        if (result := results.get(m.marker))
        and (result.alleles or needs_review(result, review_threshold()))
    ]


@st.dialog("Control genotypes", width="large")
def expected_dialog() -> None:
    st.caption(
        "Type what each control should be, such as 212/214. Leave a cell empty if you "
        "don't know. You can paste from a spreadsheet."
    )
    samples = project().samples
    controls = {i: s for i, s in samples.items() if s.kind == CONTROL}
    names = [sample_labels(samples)[i] for i in controls]
    markers = [m.marker for m in project().markers]
    edited = st.data_editor(
        pd.DataFrame(
            [
                {
                    "Control": label,
                    **{
                        m: genotype_text(sample.expected.get(m, []), "")
                        for m in markers
                    },
                }
                for label, sample in zip(names, controls.values())
            ]
        ),
        disabled=["Control"],
        hide_index=True,
        key="edit_expected",
    )
    lists = {m.marker for m in project().markers if m.lists_peaks}
    problems = []
    expected: dict[str, dict[str, list[int]]] = {}
    for sample_id, row in zip(controls, edited.to_dict("records")):
        expected[sample_id] = {}
        for marker in markers:
            text = str(row[marker] or "").strip()
            if not text:
                continue
            alleles = read_genotype(
                text, None if marker in lists else project().config.ploidy
            )
            if alleles is None:
                problems.append(f"{controls[sample_id].name}, {marker}: {text}")
            else:
                expected[sample_id][marker] = alleles
    if problems:
        st.error(f"Not a genotype: {'; '.join(problems)}. Type it like 212/214.")
    with st.container(horizontal=True):
        if st.button("Save", type="primary", disabled=bool(problems)):
            for sample_id, genotypes in expected.items():
                samples[sample_id].expected = genotypes
            note_change()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


def read_genotype(text: str, ploidy: int | None) -> list[int] | None:
    """Alleles from text such as 212/214, or None if it is something else.

    One allele alone means that all copies are the same. Without a ploidy, any number
    of alleles is fine.
    """
    parts = [part.strip() for part in text.replace(",", "/").split("/")]
    if not all(part.isdecimal() and int(part) > 0 for part in parts):
        return None
    alleles = sorted(map(int, parts))
    if ploidy is None:
        return sorted(set(alleles))
    if len(alleles) == 1:
        alleles *= ploidy
    return alleles if len(alleles) == ploidy else None


# --- Shared ---


def result_text(comparison: Comparison, fine: str) -> str:
    count = len(comparison.differences)
    if count:
        return f"{count} difference{'' if count == 1 else 's'}"
    return fine if comparison.compared else "Not compared"


def differences_text(comparison: Comparison, pattern: str) -> str:
    parts = [
        f"{d.marker}: {pattern.format(first=d.first, second=d.second)}"
        for d in comparison.differences
    ]
    if comparison.moved:
        way = "longer" if comparison.moved > 0 else "shorter"
        parts.insert(0, f"Everything is {abs(comparison.moved)} bp {way}")
    if comparison.skipped:
        parts.append(f"No clear genotype in both for {', '.join(comparison.skipped)}")
    return "; ".join(parts)


def colored(rows: list[dict[str, str]], *fine: str) -> object:
    def style(value: Any) -> str:
        if value in fine:
            return GOOD_STYLE if value != "No genotypes set" else ""
        return BAD_STYLE if value != "Not compared" else ""

    return pd.DataFrame(rows).style.map(style, subset=["Result"])


def left_out_text() -> str:
    """How many samples no result counts, such as "1 repeat, 1 blank"."""
    samples = project().samples
    counts: dict[str, int] = {}
    for sample_id, sample in samples.items():
        role = role_text(sample_id, samples)
        if role:
            name = sample.kind.lower() if role == sample.kind else "repeat"
            counts[name] = counts.get(name, 0) + 1
    parts = [f"{n} {name}{'' if n == 1 else 's'}" for name, n in counts.items()]
    return ", ".join(parts)

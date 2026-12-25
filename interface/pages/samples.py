"""Every sample and genotype at once, and what to do next."""

import pandas as pd
import streamlit as st

from fla_pipeline import review
from fla_pipeline.models.call import short_text
from interface.session import (
    note_change,
    open_traces,
    project,
    recall,
    review_threshold,
    samples_to_size,
)
from interface.viewer.actions import queue

# Symbols as well as colors, so status never depends on color alone.
STATUS_STYLE = {
    review.GOOD: ("", ""),
    review.CHECK: ("? ", "background-color: rgba(245, 158, 11, 0.28)"),
    review.TOO_MANY_PEAKS: ("⋯ ", "background-color: rgba(245, 158, 11, 0.28)"),
    review.FAILED: ("✕ ", "background-color: rgba(220, 38, 38, 0.2)"),
    review.ACCEPTED: ("✓ ", ""),
    review.EDITED: ("✎ ", ""),
    review.NO_CALL: ("– ", ""),
}
ALL, TO_CHECK, GOOD = "All", "To check", "Good"
STATUS_COLOR = {
    TO_CHECK: "color: #d97706; font-weight: 600",
    GOOD: "color: #16a34a",
}


def plural(count: int, noun: str) -> str:
    return f"{count} {noun}{'' if count == 1 else 's'}"


def next_card(waiting: list[tuple[str, str]]) -> None:
    calls = project().calls()
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        if not calls:
            st.markdown(
                "**Next** · Select a range in a trace to genotype it.", width="stretch"
            )
            if st.button("Open traces", type="primary"):
                st.switch_page("interface/pages/traces.py")
        elif waiting:
            sample_id, marker = waiting[0]
            sample = project().samples[sample_id]
            result = (sample.marker_results or {})[marker]
            reason = result.qc_flags[0] if result.qc_flags else "It is not certain."
            st.markdown(
                f"**Next** · {plural(len(waiting), 'call')} to check. First is "
                f"{sample.name}, {marker}. {reason}",
                width="stretch",
            )
            if st.button(f"Check {sample.name}", type="primary", key="next_check"):
                open_traces(sample_id, marker)
                st.rerun()
        else:
            st.markdown("**Next** · Every call is good or reviewed.", width="stretch")
            if st.button("See the results", type="primary"):
                st.switch_page("interface/pages/results.py")


def sizing_card() -> None:
    to_size = samples_to_size()
    if not to_size:
        return
    first = project().samples[to_size[0]]
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        st.markdown(
            f"**Sizing** · {plural(len(to_size), 'sample')} to check before trusting "
            f"the genotypes. First is {first.name}.",
            width="stretch",
        )
        if st.button("Check sizing", type="primary"):
            open_traces(to_size[0], standard=True)
            st.rerun()


def sample_status(sample_id: str, open_samples: set[str]) -> str:
    if not project().samples[sample_id].marker_results:
        return ""
    return TO_CHECK if sample_id in open_samples else GOOD


def filtered(statuses: dict[str, str]) -> list[str]:
    counts = {
        ALL: len(statuses),
        TO_CHECK: sum(s == TO_CHECK for s in statuses.values()),
        GOOD: sum(s == GOOD for s in statuses.values()),
    }
    stored = st.session_state.get("samples_filter", ALL)
    # The browser clears the choice when its labels change, so the key changes with
    # the counts and each new control starts from the stored choice.
    chosen = st.segmented_control(
        "Show",
        list(counts),
        format_func=lambda name: f"{name} {counts[name]}",
        default=stored,
        key="samples_filter_" + "_".join(map(str, counts.values())),
        label_visibility="collapsed",
    )
    st.session_state["samples_filter"] = chosen = chosen or ALL
    return [s for s, status in statuses.items() if chosen in (ALL, status)]


def open_cell(key: str, sample_ids: list[str]) -> None:
    cells = st.session_state[key]["selection"]["cells"]
    if cells:
        row, column = cells[0]
        markers = {m.marker for m in project().markers}
        open_traces(sample_ids[row], column if column in markers else None)


def samples_table(sample_ids: list[str], statuses: dict[str, str]) -> None:
    samples = project().samples
    markers = [m.marker for m in project().markers]
    rows, styles = [], []
    for sample_id in sample_ids:
        sample = samples[sample_id]
        row = {"Sample": sample.name, "Population": sample.population}
        style = dict.fromkeys(row, "")
        if markers:
            row["Status"] = statuses[sample_id]
            style["Status"] = STATUS_COLOR.get(statuses[sample_id], "")
        else:
            found = (sample.peaks or {}).items()
            row["Peaks"] = str(sum(len(p) for dye, p in found if dye != "LIZ"))
            row["File"] = f"{sample_id}.fsa"
            style |= {"Peaks": "", "File": ""}
        for marker in markers:
            result = (sample.marker_results or {}).get(marker)
            if result is None:
                row[marker], style[marker] = "", ""
                continue
            status = review.call_status(result, review_threshold())
            symbol, style[marker] = STATUS_STYLE[status]
            row[marker] = symbol + short_text(result)
        rows.append(row)
        styles.append(style)
    style_df = pd.DataFrame(styles)
    key = f"samples_{st.session_state.get('samples_filter', ALL)}"
    st.dataframe(
        pd.DataFrame(rows).style.apply(lambda _: style_df, axis=None),
        key=key,
        hide_index=True,
        height="auto" if len(rows) <= 14 else 16 * 35 + 3,
        column_config={"Sample": st.column_config.TextColumn(pinned=True)},
        on_select=lambda: open_cell(key, sample_ids),
        selection_mode="single-cell",
    )
    text = "Select a genotype to open its trace."
    if markers:
        text += (
            " ? to check · ⋯ too many peaks · ✕ no peaks · ✓ accepted · ✎ edited · "
            "– reviewed as no call"
        )
    st.caption(text)


def save_samples(edited: pd.DataFrame) -> None:
    samples = project().samples
    kept = {}
    for (sample_id, sample), row in zip(samples.items(), edited.to_dict("records")):
        for field in ("Sample Name", "Population"):
            if isinstance(row[field], str) and row[field].strip():
                sample.metadata[field] = row[field].strip()
        if not row["Remove"]:
            kept[sample_id] = sample
    note_change()
    if len(kept) < len(samples):
        project().samples = kept
        recall()


@st.dialog("Edit samples", width="large")
def edit_dialog() -> None:
    st.caption(
        "Type any population name. Copy and paste works across cells, also from a "
        "spreadsheet."
    )
    edited = st.data_editor(
        pd.DataFrame(
            [
                {
                    "File": f"{sample_id}.fsa",
                    "Sample Name": sample.name,
                    "Population": sample.population,
                    "Remove": False,
                }
                for sample_id, sample in project().samples.items()
            ]
        ),
        disabled=["File"],
        width="stretch",
        hide_index=True,
        num_rows="fixed",
        key="edit_samples",
    )
    removed = int(edited["Remove"].sum())
    if removed:
        st.warning(f"{plural(removed, 'sample')} will be removed, with any reviews.")
    with st.container(horizontal=True):
        if st.button("Save", type="primary", key="save_samples"):
            save_samples(edited)
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


def review_settings() -> None:
    with st.popover("Review settings", icon=":material/tune:"):
        st.session_state["reviewer"] = st.text_input(
            "Your name (saved with each decision)",
            value=st.session_state.get("reviewer", ""),
        )
        st.session_state["review_threshold"] = st.slider(
            "Check calls below this confidence", 0.0, 1.0, review_threshold(), step=0.05
        )


def changed_calls() -> None:
    changes = st.session_state.get("changed_calls")
    if changes:
        with st.expander(
            f"{plural(len(changes), 'automatic genotype')} changed when calling again",
            icon=":material/difference:",
        ):
            st.dataframe(pd.DataFrame(changes), hide_index=True)


def run() -> None:
    samples = project().samples
    if not samples:
        st.info("No samples yet. Add .fsa files first.")
        return
    waiting = queue()
    st.subheader("This session")
    parts = [plural(len(samples), "sample")]
    if project().markers:
        parts.append(plural(len(project().markers), "marker"))
        parts.append(plural(len(project().calls()), "call"))
    st.caption(" · ".join(parts))
    sizing_card()
    next_card(waiting)
    changed_calls()

    open_samples = {sample_id for sample_id, _ in waiting}
    statuses = {s: sample_status(s, open_samples) for s in samples}
    with st.container(horizontal=True, vertical_alignment="center"):
        sample_ids = list(samples)
        if project().markers:
            sample_ids = filtered(statuses)
        st.space("stretch")
        review_settings()
        if st.button("Edit samples...", icon=":material/edit:"):
            edit_dialog()
    if sample_ids:
        samples_table(sample_ids, statuses)
    else:
        st.info("No samples to show here.")


run()

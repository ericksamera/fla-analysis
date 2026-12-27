"""Every sample and genotype at once, and what to do next."""

from collections import Counter

import pandas as pd
import streamlit as st

from fla_pipeline import review
from fla_pipeline.models.call import short_text
from fla_pipeline.models.sample import KINDS, SAMPLE
from fla_pipeline.repeats import Role, role_text, settle_repeats, suggest_roles
from interface.components.known_samples import known_samples_section
from interface.components.tables import sample_list_dialog, some_names
from interface.session import (
    note_change,
    open_traces,
    project,
    recall,
    review_threshold,
    sample_labels,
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
    review.EMPTY: ("", "color: #6b7280"),
}
MOST_ROWS = 16  # that fit on a laptop screen. The table scrolls if there are more
ALL, TO_CHECK, GOOD = "All", "To check", "Good"
STATUS_COLOR = {
    TO_CHECK: "color: #d97706; font-weight: 600",
    GOOD: "color: #16a34a",
}


def plural(count: int, noun: str) -> str:
    return f"{count} {noun}{'' if count == 1 else 's'}"


def next_step(waiting: list[tuple[str, str]]) -> None:
    """At the end of the title's row."""
    if not project().calls():
        st.markdown("Select a range in a trace to genotype it.", width="content")
        if st.button("Open traces", type="primary"):
            st.switch_page("interface/pages/traces.py")
    elif waiting:
        sample_id, marker = waiting[0]
        sample = project().samples[sample_id]
        result = (sample.marker_results or {})[marker]
        reason = result.qc_flags[0] if result.qc_flags else "It is not certain."
        st.markdown(f"{plural(len(waiting), 'call')} to check", width="content")
        if st.button(
            f"Check {sample.name}",
            type="primary",
            key="next_check",
            help=f"{marker}: {reason}",
        ):
            open_traces(sample_id, marker)
            st.rerun()
    else:
        st.markdown("Every call is good or reviewed", width="content")
        if st.button("See the results", type="primary"):
            st.switch_page("interface/pages/results.py")


def roles_card() -> None:
    """Offer to fill in repeats, controls and blanks if the names point to them."""
    if st.session_state.get("roles_dismissed"):
        return
    suggested = suggest_roles(project().samples, project().pools)
    if not suggested:
        return
    samples = project().samples
    counts = Counter(
        "repeat" if role.repeat_of else role.kind.lower()
        for i, role in suggested.items()
        if (role.kind, role.repeat_of) != (samples[i].kind, samples[i].repeat_of)
    )
    pools = {r.pool for i, r in suggested.items() if r.pool != samples[i].pool}
    if pools:
        counts["pool"] = len(pools)
    names = " and ".join(plural(n, kind) for kind, n in sorted(counts.items()))
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        st.markdown(
            f"**File names** · These look like {names}. Check them, so that each "
            "file is used for what it is.",
            width="stretch",
        )
        if st.button("Look at them"):
            edit_dialog(suggested)
        if st.button("Not now"):
            st.session_state["roles_dismissed"] = True
            st.rerun()


def pools_card() -> None:
    """What does not fit together yet. Nothing is shown if all of it does."""
    if not project().pools:
        return
    samples, joined = project().samples, project().joined()
    problems = []
    without = [s.name for s in samples.values() if not s.pool]
    if without and any(m.pool for m in project().markers):
        problems.append(
            f"No pool, so most markers are not looked for: {some_names(without)}"
        )
    for pool in project().pools:
        missing = [
            samples[i].name for i, gone in joined.missing.items() if pool in gone
        ]
        if missing:
            problems.append(f"No file in {pool}: {some_names(missing)}")
    if joined.unclear:
        problems.append(
            f"Not joined, because a pool has several files with the same name: "
            f"{some_names(joined.unclear)}. Say which are repeats, or rename them"
        )
    if joined.differing:
        problems.append(
            f"Files in different populations: {some_names(joined.differing)}. The "
            "first one counts"
        )
    suggested = project().suggest_marker_pools()
    # Their peaks can't tell if markers of two pools share a dye and range.
    unsure = [
        m.marker for m in project().markers if not m.pool and m.marker not in suggested
    ]
    if unsure and len({s.pool for s in samples.values() if s.pool}) > 1:
        problems.append(
            f"Looked for in every file: {some_names(unsure)}. If they are in one pool, "
            "choose it in Markers"
        )
    if not problems and not suggested:
        return
    with st.container(border=True):
        st.markdown("**Pools**" + "".join(f"\n- {problem}." for problem in problems))
        if suggested:
            by_pool = {
                pool: [name for name, p in suggested.items() if p == pool]
                for pool in sorted(set(suggested.values()))
            }
            text = "; ".join(
                f"{some_names(names)} in {pool}" for pool, names in by_pool.items()
            )
            with st.container(horizontal=True, vertical_alignment="center"):
                st.markdown(
                    f"Going by their peaks, these markers belong to one pool: {text}. "
                    "They are looked for in every file until you say so.",
                    width="stretch",
                )
                if st.button("Use these pools", type="primary"):
                    for marker in project().markers:
                        marker.pool = suggested.get(marker.marker, marker.pool)
                    note_change()
                    recall()
                    st.rerun()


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
    roles = {s: role_text(s, samples) for s in samples}
    rows, styles = [], []
    for sample_id in sample_ids:
        sample = samples[sample_id]
        row = {"Sample": sample.name, "Population": sample.population}
        if project().pools:
            row["Pool"] = sample.pool
        if any(roles[s] for s in sample_ids):
            row["Role"] = roles[sample_id]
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
            row[marker] = symbol + short_text(
                result, "empty" if status == review.EMPTY else "no call"
            )
        rows.append(row)
        styles.append(style)
    style_df = pd.DataFrame(styles)
    longest = max(len(row["Sample"]) for row in rows)
    key = f"samples_{st.session_state.get('samples_filter', ALL)}"
    st.dataframe(
        pd.DataFrame(rows).style.apply(lambda _: style_df, axis=None),
        key=key,
        hide_index=True,
        height="auto" if len(rows) <= MOST_ROWS else (MOST_ROWS + 1) * 35 + 3,
        column_config={
            "Sample": st.column_config.TextColumn(
                pinned=True, width=min(240, 24 + 8 * longest)
            )
        },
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
    ids = {label: sample_id for sample_id, label in sample_labels(samples).items()}
    before = [(s.kind, s.repeat_of, s.pool) for s in samples.values()]
    removed = set()
    for sample_id, row in zip(edited.index, edited.to_dict("records")):
        sample = samples[sample_id]
        for field in ("Sample Name", "Population"):
            if isinstance(row[field], str) and row[field].strip():
                sample.metadata[field] = row[field].strip()
        sample.kind = row["Kind"] or SAMPLE
        sample.pool = row["Pool"].strip() if isinstance(row["Pool"], str) else ""
        sample.repeat_of = ids.get(row["Repeat of"] or "", "")
        if row["Remove"]:
            removed.add(sample_id)
    settle_repeats(samples)
    note_change()
    after = [(s.kind, s.repeat_of, s.pool) for s in samples.values()]
    if removed or before != after:
        project().samples = {i: s for i, s in samples.items() if i not in removed}
        recall()


@st.dialog("Edit samples", width="large")
def edit_dialog(suggested: dict[str, Role] | None = None) -> None:
    suggested = suggested or {}
    samples = project().samples
    labels = sample_labels(samples)
    # What was filled in comes first, so that it can be checked.
    rows = {i: samples[i] for i in sorted(samples, key=lambda i: i not in suggested)}
    st.caption(
        "Type any population name. Copy and paste works across cells, also from a "
        "spreadsheet. Repeats, controls and blanks check the other samples, and don't "
        "count in results. Files with the same sample name in different pools are "
        "joined."
    )
    if suggested:
        st.info(
            f"{plural(len(suggested), 'sample')} filled in from the names, at the "
            "top of the table. Nothing changes until you save."
        )
    edited = st.data_editor(
        pd.DataFrame(
            [
                {
                    "File": f"{sample_id}.fsa",
                    "Sample Name": role.name,
                    "Population": sample.population,
                    "Pool": role.pool,
                    "Kind": role.kind,
                    "Repeat of": labels.get(role.repeat_of),
                    "Remove": False,
                }
                for sample_id, sample in rows.items()
                for role in [
                    suggested.get(
                        sample_id,
                        Role(sample.kind, sample.repeat_of, sample.pool, sample.name),
                    )
                ]
            ],
            index=list(rows),
        ),
        disabled=["File"],
        column_config={
            "Pool": st.column_config.TextColumn(
                help="The set of markers in the tube. Leave empty without pools."
            ),
            "Kind": st.column_config.SelectboxColumn(options=KINDS, required=True),
            "Repeat of": st.column_config.SelectboxColumn(
                options=list(labels.values()),
                help="The first run of the same sample, if this one is a repeat",
            ),
        },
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
    parts = [plural(len(samples), "sample")]
    if project().pools:
        count = len(set(project().joined().first.values()))
        parts = [plural(count, "sample"), plural(len(samples), "file")]
    if project().markers:
        parts.append(plural(len(project().markers), "marker"))
        parts.append(plural(len(project().calls()), "call"))
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader(project().name or "This session", width="content")
        st.caption(" · ".join(parts), width="content")
        st.space("stretch")
        next_step(waiting)
    sizing_card()
    roles_card()
    pools_card()
    changed_calls()

    open_samples = {sample_id for sample_id, _ in waiting}
    statuses = {s: sample_status(s, open_samples) for s in samples}
    with st.container(horizontal=True, vertical_alignment="center"):
        sample_ids = list(samples)
        if project().markers:
            sample_ids = filtered(statuses)
        st.space("stretch")
        review_settings()
        if st.button("Sample list...", icon=":material/list_alt:"):
            sample_list_dialog()
        if st.button("Edit samples...", icon=":material/edit:"):
            edit_dialog()
    if sample_ids:
        samples_table(sample_ids, statuses)
    else:
        st.info("No samples to show here.")
    known_samples_section()


run()

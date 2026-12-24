"""See every call at once and work through the doubtful ones."""

import pandas as pd
import streamlit as st

from fla_pipeline import review
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.export.tables import review_table
from fla_pipeline.models.call import genotype_text
from fla_pipeline.models.sample import Sample
from interface.components.calling import changed_calls_notice, outdated_notice
from interface.components.review_actions import (
    Item,
    complete_genotype,
    go_to,
    open_cell,
    parse_alleles,
    reset_call,
    save_call,
    toggle_peak,
    undo_last,
)
from interface.plotting.channel_traces import make_review_figure
from interface.session import project

# Symbols as well as colors, so status never depends on color alone.
STATUS_STYLE = {
    review.GOOD: ("", ""),
    review.CHECK: ("? ", "background-color: rgba(245, 158, 11, 0.35)"),
    review.FAILED: ("✕ ", "background-color: rgba(220, 38, 38, 0.28)"),
    review.ACCEPTED: ("✓ ", "background-color: rgba(22, 163, 74, 0.22)"),
    review.EDITED: ("✎ ", "background-color: rgba(37, 99, 235, 0.25)"),
    review.NO_CALL: ("– ", "background-color: rgba(120, 120, 120, 0.25)"),
}


def summary(statuses: dict[Item, str]) -> None:
    counts = pd.Series(list(statuses.values())).value_counts()
    reviewed = [review.ACCEPTED, review.EDITED, review.NO_CALL]
    to_review = counts.get(review.CHECK, 0) + counts.get(review.FAILED, 0)
    st.metric("Calls", len(statuses), width=100)
    st.metric("Good", int(counts.get(review.GOOD, 0)), width=100)
    st.metric("To review", int(to_review), width=100)
    st.metric("Reviewed", int(sum(counts.get(s, 0) for s in reviewed)), width=100)


def results_grid(
    samples: dict[str, Sample],
    markers: list[str],
    statuses: dict[Item, str],
    current: Item | None,
) -> None:
    only_open = st.toggle("Only samples to review", key="grid_only_open")
    open_samples = {
        sid for (sid, _), s in statuses.items() if s in (review.CHECK, review.FAILED)
    }
    sample_ids = [s for s in samples if not only_open or s in open_samples]
    if not sample_ids:
        st.caption("No samples left to review.")
        return

    rows, styles = [], []
    for sid in sample_ids:
        row = {"Sample": samples[sid].name}
        style = {"Sample": ""}
        for marker in markers:
            status = statuses.get((sid, marker))
            if status is None:
                row[marker], style[marker] = "", ""
                continue
            symbol, css = STATUS_STYLE[status]
            if (sid, marker) == current:
                symbol = "▶ "
                css += "; font-weight: bold"
            alleles = (samples[sid].marker_results or {})[marker].alleles
            row[marker] = symbol + genotype_text(alleles, "—")
            style[marker] = css
        rows.append(row)
        styles.append(style)

    style_df = pd.DataFrame(styles)
    grid_key = f"results_grid_{only_open}"
    st.dataframe(
        pd.DataFrame(rows).style.apply(lambda _: style_df, axis=None),
        key=grid_key,
        height=560,
        hide_index=True,
        column_config={"Sample": st.column_config.TextColumn(pinned=True)},
        on_select=lambda: open_cell(grid_key, sample_ids),
        selection_mode="single-cell",
    )
    st.caption("? check · ✕ failed · ✓ accepted · ✎ edited · – no call (reviewed)")


def review_panel(
    item: Item,
    items: list[Item],
    marker: MarkerConfig,
    config: GlobalConfig,
    threshold: float,
) -> None:
    sample = project().samples[item[0]]
    result = (sample.marker_results or {})[item[1]]
    ploidy = 1 if config.ploidy == 1 else 2

    if item in items:
        index = items.index(item)
        following = items[(index + 1) % len(items)]
        before = items[index - 1]
        place = f"{index + 1} of {len(items)}"
    else:
        following = before = items[0] if items else item
        place = "opened from the table"
    after_saving = following if following != item else None

    status = review.call_status(result, threshold)
    name = sample.name
    st.markdown(f"#### {name} · {item[1]} · {genotype_text(result.alleles)}")
    st.caption(
        f"{status} · confidence {review.automatic_confidence(result):.2f} · {place}"
    )
    if review.automatic_call_changed(result):
        st.warning(
            "The automatic call has changed since this was reviewed. It is now "
            f"{genotype_text(review.automatic_alleles(result))}."
        )

    nonce = st.session_state.get("review_nonce", 0)
    suffix = f"{sample.sample_uid}_{marker.marker_uid}_{nonce}"
    picks_key, note_key = f"picks_{suffix}", f"note_{suffix}"

    if status in (review.CHECK, review.FAILED) and result.qc_flags:
        st.markdown(f":material/flag: **{result.qc_flags[0]}**")

    candidates: dict[int, review.Candidate] = {}
    if sample.trace is not None:
        candidates = review.candidate_peaks(sample, marker, config)
    current = list(dict.fromkeys(result.alleles))
    st.session_state.setdefault(picks_key, current)
    picks = list(st.session_state[picks_key] or [])

    if sample.trace is None:
        st.info("This sample has no trace data.")
    else:
        plot_key = f"plot_{suffix}_{st.session_state.get('plot_nonce', 0)}"
        with st.container(horizontal=True):
            zoom = st.toggle("Zoom in on small peaks", key="review_zoom")
            other_dyes = st.toggle("Show other dyes", key="review_other_dyes")
        st.plotly_chart(
            make_review_figure(
                sample, marker, config, candidates, picks, other_dyes, zoom
            ),
            key=plot_key,
            on_select=lambda: toggle_peak(plot_key, picks_key, ploidy),
            selection_mode="points",
            config={"displayModeBar": False},
        )

    # The buttons depend on the choices below, but belong right under the plot.
    actions = st.container()
    # Ignored peaks can be clicked in the plot; listing them all would be clutter.
    used = {size for size, c in candidates.items() if not c.ignored}
    options = sorted({*used, *current, *picks})
    if options:
        st.pills(
            "Alleles (click peaks in the plot, or choose here; gray peaks were ignored)",
            options,
            selection_mode="multi",
            key=picks_key,
            format_func=lambda size: (
                f"{size} bp · {candidates[size].intensity:,.0f}"
                + (" (ignored)" if candidates[size].ignored else "")
                if size in candidates
                else f"{size} bp"
            ),
        )
    typed_column, note_column = st.columns(2)
    typed = typed_column.text_input(
        "Or type sizes", placeholder="98/100", key=f"typed_{suffix}"
    )
    note_column.text_input("Reason (optional)", key=note_key)

    chosen: list[int] = []
    try:
        chosen = (
            parse_alleles(typed, ploidy)
            if typed.strip()
            else complete_genotype(picks, ploidy)
        )
    except ValueError as error:
        st.error(str(error))

    changed = bool(chosen) and chosen != result.alleles
    # Peaks that calling ignored come last, however tall.
    tallest = max(
        candidates,
        key=lambda s: (not candidates[s].ignored, candidates[s].intensity),
        default=None,
    )

    def save_args(alleles: list[int]) -> tuple:
        return (item, alleles, note_key, after_saving)

    with actions.container(horizontal=True):
        st.button(
            (f"Accept {genotype_text(result.alleles)}" if result.alleles else "Accept"),
            key="review_accept",
            shortcut="A",
            type="secondary" if changed else "primary",
            disabled=not result.alleles or changed,
            on_click=save_call,
            args=save_args(result.alleles),
        )
        st.button(
            f"Save {genotype_text(chosen)}" if changed else "Save choice",
            key="review_save",
            shortcut="S",
            type="primary" if changed else "secondary",
            disabled=not changed,
            on_click=save_call,
            args=save_args(chosen),
        )
        if ploidy == 2:
            homozygous = [tallest, tallest] if tallest is not None else []
            st.button(
                f"Homozygous {tallest}" if tallest is not None else "Homozygous",
                key="review_homozygous",
                shortcut="H",
                disabled=not homozygous,
                on_click=save_call,
                args=save_args(homozygous),
            )
        st.button(
            "No call",
            key="review_no_call",
            shortcut="N",
            on_click=save_call,
            args=save_args([]),
        )
    with actions.container(horizontal=True):
        st.button(
            "Previous",
            key="review_previous",
            shortcut="Left",
            disabled=len(items) < 2,
            on_click=go_to,
            args=(before,),
        )
        st.button(
            "Next",
            key="review_next",
            shortcut="Right",
            disabled=not items or following == item,
            on_click=go_to,
            args=(following,),
        )
        st.button(
            "Undo",
            key="review_undo_button",
            shortcut="U",
            disabled=not st.session_state.get("review_undo"),
            on_click=undo_last,
        )
        if result.review:
            st.button(
                "Reset to automatic",
                key="review_reset",
                on_click=reset_call,
                args=(item,),
            )

    if result.qc_flags:
        with st.expander("Why this call?", expanded=status == review.CHECK):
            for flag in result.qc_flags:
                st.markdown(f"- {flag}")
    if result.review_history:
        with st.expander(f"History ({len(result.review_history)})"):
            for entry in reversed(result.review_history):
                who = entry["reviewer"] or "Unnamed reviewer"
                note = f" Reason: {entry['note']}" if entry["note"] else ""
                st.text(
                    f"{entry['time']}  {who}: {entry['action']}, "
                    f"{genotype_text(entry['from'])} → {genotype_text(entry['to'])}."
                    f"{note}"
                )


def run() -> None:
    state = st.session_state
    current_project = project()
    samples = current_project.called_samples
    marker_configs = {m.marker: m for m in current_project.markers}
    config = current_project.config
    calls = current_project.calls()

    st.title("Results & Review")
    if not calls:
        st.info("No results yet. Run genotype calling in Experiment Setup first.")
        return

    uncalled = len(current_project.samples) - len(samples)
    if uncalled:
        st.warning(
            f"{uncalled} sample{'s have' if uncalled > 1 else ' has'} not been called "
            "yet. Run genotype calling again to include them."
        )
    outdated_notice()
    changed_calls_notice()

    header = st.container(horizontal=True, vertical_alignment="bottom")
    # Widget state is dropped when leaving the page, so keep a copy of each value.
    state["reviewer"] = header.text_input(
        "Your name (saved with each decision)",
        value=state.get("reviewer", ""),
        width=250,
    )
    with header.popover("Review settings", icon=":material/tune:"):
        order = st.selectbox("Order", ["Least certain first", "Marker by marker"])
        state["review_threshold"] = st.slider(
            "Review calls below this confidence",
            0.0,
            1.0,
            state.get("review_threshold", review.DEFAULT_REVIEW_THRESHOLD),
            step=0.05,
        )
    threshold = state["review_threshold"]

    results = {(c.sample_id, c.marker): c.result for c in calls}
    statuses = {i: review.call_status(r, threshold) for i, r in results.items()}
    queue = [i for i in results if statuses[i] in (review.CHECK, review.FAILED)]
    if order == "Marker by marker":
        names = list(marker_configs)
        queue.sort(key=lambda i: names.index(i[1]))
    else:
        queue.sort(key=lambda i: review.automatic_confidence(results[i]))

    current = state.get("review_item")
    if current not in results:
        current = queue[0] if queue else None
        state["review_item"] = current

    with header:
        summary(statuses)
    grid_column, panel_column = st.columns([4, 5], gap="medium")
    with grid_column:
        results_grid(samples, list(marker_configs), statuses, current)
        st.download_button(
            "Download results (CSV)",
            data=review_table(calls, threshold).to_csv(index=False),
            file_name="fla_results.csv",
            mime="text/csv",
            icon=":material/download:",
            on_click="ignore",
        )
    with panel_column:
        if not queue:
            st.success("Nothing left to review.", icon=":material/check_circle:")
        if current is None:
            st.caption("Select any cell in the table to see its trace.")
        else:
            review_panel(current, queue, marker_configs[current[1]], config, threshold)


run()

"""Set up markers, and check that their bins sit on their peaks."""

import json
from typing import Any

import pandas as pd
import streamlit as st

from fla_pipeline.analysis.alleles import allele_summary, marker_peaks, split_samples
from fla_pipeline.analysis.shared_peaks import presence_table, shared_peaks
from fla_pipeline.analysis.standouts import settings_problem
from fla_pipeline.analysis.suggest import (
    FEWEST_SAMPLES,
    Suggestion,
    suggest_settings,
)
from fla_pipeline.calling.peak_list import SMALLEST_SHARE
from fla_pipeline.config import Ladder, MarkerConfig
from fla_pipeline.config.marker_config import SplitPeaks
from fla_pipeline.marker_table import overlapping
from interface.colors import MARKER_DYES
from interface.components.files import add_files_dialog
from interface.components.marker_check import marker_check_section
from interface.components.tables import marker_table_dialog
from interface.plotting.bin_plot import make_bin_figure
from interface.session import (
    note_change,
    open_traces,
    project,
    read_marker_as,
    recall,
    review_threshold,
    sample_labels,
    set_ploidy,
)

LEARNED, BY_HAND, NONE = "Learned from peaks", "Set by hand", "None"


def changed() -> None:
    note_change()
    recall()


def choose_marker(markers: list[MarkerConfig]) -> MarkerConfig:
    by_uid = {m.marker_uid: m for m in markers}
    stored = st.session_state.get("marker_shown")
    if stored not in by_uid:
        stored = markers[0].marker_uid
    # A new key when names change, because the browser clears the choice then.
    chosen = st.segmented_control(
        "Marker",
        list(by_uid),
        format_func=lambda uid: by_uid[uid].marker,
        default=stored,
        key=f"markers_{hash(tuple((m.marker_uid, m.marker) for m in markers))}",
        label_visibility="collapsed",
    )
    st.session_state["marker_shown"] = chosen = chosen or stored
    return by_uid[chosen]


@st.dialog("Delete marker?", width="small")
def delete_dialog(marker_uid: str, name: str) -> None:
    st.markdown(f"**{name}**, its genotypes and their reviews will be removed.")
    with st.container(horizontal=True):
        if st.button("Delete", type="primary", key=f"confirm_delete_{marker_uid}"):
            project().remove_marker(marker_uid)
            changed()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


def edit_marker(marker: MarkerConfig) -> None:
    """Every valid change is applied, and genotypes called again, at once."""
    uid = marker.marker_uid
    columns = st.columns([3, 2, 2, 2, 2, 3], vertical_alignment="bottom")
    name = columns[0].text_input("Name", marker.marker, key=f"marker_{uid}").strip()
    # Keep an unrecognized imported dye visible, so that it can be corrected.
    dyes = list(dict.fromkeys([*MARKER_DYES, marker.channel]))
    dye = columns[1].selectbox(
        "Dye", dyes, index=dyes.index(marker.channel), key=f"channel_{uid}"
    )
    low = columns[2].number_input(
        "From (bp)", min_value=0, value=marker.bins[0], key=f"bmin_{uid}"
    )
    high = columns[3].number_input(
        "To (bp)", min_value=0, value=marker.bins[1], key=f"bmax_{uid}"
    )
    repeat = columns[4].number_input(
        "Repeat (bp)", min_value=1, value=marker.repeat_unit or 1, key=f"repeat_{uid}"
    )
    fixed = bool(marker.ladder and marker.ladder.fixed)
    mode = NONE if not marker.binning_enabled else BY_HAND if fixed else LEARNED
    modes = [LEARNED, BY_HAND, NONE]
    new_mode = columns[5].selectbox(
        "Bins", modes, index=modes.index(mode), key=f"mode_{uid}_{mode}"
    )

    if marker.channel not in MARKER_DYES:
        st.warning(
            f"Unknown dye '{marker.channel}'. Choose one of {', '.join(MARKER_DYES)}."
        )
    if low > high:
        st.error(
            f"From ({low}) is above To ({high}). The last valid range, "
            f"{marker.bins[0]}–{marker.bins[1]}, is used until this is corrected."
        )
    taken = {m.marker for m in project().markers if m.marker_uid != uid}
    if not name or name in taken:
        st.error(
            f"Each marker needs its own name. '{marker.marker}' is used until this is "
            "corrected."
        )
    elif name != marker.marker:
        project().rename_marker(marker, name)
        note_change()
        st.rerun()

    if low < project().config.min_peak_position:
        st.warning(
            f"Peaks below {project().config.min_peak_position} bp are hidden, so they "
            "are not read here either. You can change that in Calling settings."
        )
    problem = problem_of(marker)
    if problem:
        st.warning(problem)
    before = marker.model_dump()
    marker.channel = dye
    marker.repeat_unit = repeat
    if low <= high:
        marker.bins = (low, high)
    if new_mode != mode:
        set_bin_mode(marker, new_mode)
    if marker.model_dump() != before:
        changed()
        st.rerun()


def problem_of(marker: MarkerConfig) -> str:
    calls = [c for c in project().calls() if c.marker == marker.marker and not c.role]
    return settings_problem(marker, (c.alleles for c in calls))


def use_suggestion(uid: str, suggestion: Suggestion) -> None:
    """Fill in the fields above, which then change the marker as if typed."""
    st.session_state[f"bmin_{uid}"] = suggestion.low
    st.session_state[f"bmax_{uid}"] = suggestion.high
    if suggestion.repeat:
        st.session_state[f"repeat_{uid}"] = suggestion.repeat


def keep_range(marker: MarkerConfig) -> None:
    """Don't suggest another range again, unless this one changes."""
    kept = st.session_state.setdefault("range_kept", {})
    kept[marker.marker_uid] = marker.bins


def suggest_section(marker: MarkerConfig) -> None:
    """A range and repeat that fit the peaks. Shown unasked if some alleles are outside."""
    uid = marker.marker_uid
    if not project().samples:
        return
    found = suggest_settings(project(), marker)
    asked = st.session_state.get("suggest_for") == uid
    kept = st.session_state.get("range_kept", {}).get(uid) == marker.bins
    missed = found.outside if found and not found.fits(marker) and not kept else 0
    if not (asked or missed or problem_of(marker)):
        if st.button(
            "Suggest from peaks",
            icon=":material/auto_fix_high:",
            help="Works out the range and repeat length from the peaks of all samples",
        ):
            st.session_state["suggest_for"] = uid
            st.rerun()
        return
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        if found is None:
            st.markdown(
                f"**Nothing to suggest** · At least {FEWEST_SAMPLES} samples need "
                f"{marker.channel} peaks that belong to no other marker.",
                width="stretch",
            )
        elif found.fits(marker):
            st.markdown(
                f"**These settings fit the peaks** · {found.samples} of {found.of} "
                "samples have peaks here.",
                width="stretch",
            )
        else:
            repeat = f", repeat {found.repeat} bp" if found.repeat else ""
            source = (
                f"Stutter is {found.repeat} bp shorter than the alleles."
                if found.repeat
                else "The stutter is too faint to tell the repeat length."
            )
            low, high = marker.bins
            outside = (
                f"{found.outside} {'has' if found.outside == 1 else 'have'} one "
                f"outside {low}\u2013{high}. "
                if found.outside
                else ""
            )
            st.markdown(
                f"**Suggested: {found.low}–{found.high} bp{repeat}** · "
                f"{found.samples} of {found.of} samples have peaks here. {outside}"
                f"{source}",
                width="stretch",
            )
            st.button(
                "Use these",
                type="primary",
                on_click=use_suggestion,
                args=(uid, found),
            )
            if missed and not asked:
                st.button("Keep mine", on_click=keep_range, args=(marker,))
        if asked:
            st.button("Close", on_click=st.session_state.pop, args=("suggest_for",))


def edit_pool(marker: MarkerConfig) -> None:
    """Which files the marker is looked for in. Only shown if there are pools."""
    pools = ["", *project().pools]
    if len(pools) == 1:
        return
    pool = st.selectbox(
        "Pool",
        pools,
        index=pools.index(marker.pool),
        format_func=lambda name: name or "All files",
        key=f"pool_{marker.marker_uid}_{'_'.join(pools)}",
        width=180,
        help="The marker is only looked for in files of this pool. Files get their "
        "pool in Edit samples.",
    )
    if pool != marker.pool:
        marker.pool = pool
        changed()
        st.rerun()


def edit_reading(marker: MarkerConfig) -> None:
    """Choose between a genotype and a peak list."""
    names = {"genotype": "Genotype", "peaks": "Peak list"}
    uid = marker.marker_uid
    with st.container(horizontal=True, vertical_alignment="bottom"):
        chosen = st.segmented_control(
            "Read as",
            list(names),
            format_func=names.__getitem__,
            default=marker.read_as,
            key=f"read_as_{uid}_{marker.read_as}",
            help="A genotype has one or two alleles. A peak list has any number, for "
            "polyploids or a repeat found in many places. Switching undoes reviews of "
            "this marker.",
        )
        if marker.lists_peaks:
            most = st.number_input(
                "Most alleles (0: any number)",
                min_value=0,
                value=marker.most_alleles or 0,
                key=f"most_{uid}",
                width=220,
                help="For a polyploid, its ploidy. Samples with more go to review.",
            )
            if (most or None) != marker.most_alleles:
                marker.most_alleles = most or None
                changed()
                st.rerun()
        edit_pool(marker)
    if chosen and chosen != marker.read_as:
        read_marker_as(marker, chosen)
        st.rerun()
    if project().should_list_peaks(marker):
        too_many, total = project().too_many_peaks(marker)
        with st.container(border=True, horizontal=True, vertical_alignment="center"):
            st.markdown(
                f"**{too_many} of {total} samples have more than 2 strong peaks** · "
                "This is probably not one diploid locus. You can list its peaks "
                "instead, and compare samples by the peaks they share.",
                width="stretch",
            )
            if st.button("Switch to a peak list", type="primary"):
                read_marker_as(marker, "peaks")
                st.rerun()


SPLIT_CHOICES: dict[SplitPeaks, tuple[str, str]] = {
    "check": ("Ask each time", "The taller peak is used, and the call goes to review."),
    "longer": (
        "One allele, named by the longer peak",
        "Suits most markers. Every sample is read the same way.",
    ),
    "separate": ("Two separate alleles", "Only if repeated samples show it is real."),
}


def edit_split_peaks(marker: MarkerConfig) -> None:
    """How to read two peaks 1 bp apart. Only shown if there are any."""
    if (marker.repeat_unit or 1) < 2:
        return
    count = split_samples(project(), marker)
    if not count and marker.split_peaks == "check":
        return
    with st.container(border=True):
        st.markdown(
            f"**Peaks 1 bp apart in {count} sample{'' if count == 1 else 's'}** · PCR "
            "often adds one extra base to some copies, which splits one allele into "
            "two peaks. Choose once, so that every sample is read the same way."
        )
        chosen = st.radio(
            "Peaks 1 bp apart",
            list(SPLIT_CHOICES),
            index=list(SPLIT_CHOICES).index(marker.split_peaks),
            format_func=lambda name: SPLIT_CHOICES[name][0],
            captions=[about for _, about in SPLIT_CHOICES.values()],
            horizontal=True,
            key=f"split_{marker.marker_uid}",
            label_visibility="collapsed",
        )
    if chosen != marker.split_peaks:
        marker.split_peaks = chosen
        # Bins may have been on the shorter peaks. Those set by hand stay.
        if marker.ladder and not marker.ladder.fixed:
            marker.ladder = None
        changed()
        st.rerun()


PRESENT, UNSURE, ABSENT = "●", "?", "–"
PRESENCE_STYLE = {
    PRESENT: "background-color: rgba(35, 128, 90, 0.2)",
    UNSURE: "background-color: rgba(245, 158, 11, 0.28)",
}


def open_row(key: str, sample_ids: list[str], marker_name: str) -> None:
    cells = st.session_state[key]["selection"]["cells"]
    if cells:
        open_traces(sample_ids[cells[0][0]], marker_name)


def peak_list_section(marker: MarkerConfig) -> None:
    calls = [c for c in project().calls() if c.marker == marker.marker]
    table = presence_table(calls)
    shares = shared_peaks(table) * 100
    if table.empty:
        st.info("No peaks in this range yet.")
        return
    names = list(sample_labels(table.index).values())
    alleles = [column[1] for column in table.columns.tolist()]
    table.columns = pd.Index(list(map(str, alleles)))
    shown = table.map(lambda v: UNSURE if pd.isna(v) else PRESENT if v else ABSENT)
    shown.insert(0, "Sample", names)
    shown["Peaks"] = [str(len(c.alleles)) for c in calls]

    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Peaks in each sample**", width="stretch")
        st.download_button(
            "Export (CSV)",
            table.astype("Int64").set_axis(names).to_csv(index_label="Sample"),
            file_name=f"{marker.marker}_peaks.csv",
            mime="text/csv",
            icon=":material/download:",
        )
    key = f"peak_list_{marker.marker_uid}"
    st.dataframe(
        shown.style.map(lambda v: PRESENCE_STYLE.get(v, "")),
        key=key,
        hide_index=True,
        height="auto" if len(shown) <= 14 else 16 * 35 + 3,
        column_config={"Sample": st.column_config.TextColumn(pinned=True)},
        on_select=lambda: open_row(key, list(table.index), marker.marker),
        selection_mode="single-cell",
    )
    st.caption(
        f"{PRESENT} present: at least {project().config.min_peak_height:,} high and "
        f"{SMALLEST_SHARE:.0%} of the sample's tallest peak · {UNSURE} unsure: only one "
        f"of these, left out of comparisons · {ABSENT} absent. Select a sample to open "
        "its trace."
    )
    if len(table) > 1:
        st.markdown("**Shared peaks**")
        columns = {
            s: st.column_config.Column(name) for s, name in zip(table.index, names)
        }
        shares.insert(0, "Sample", names)
        st.dataframe(
            shares.style.format("{:.0f}%", subset=list(table.index), na_rep="–").map(
                share_color, subset=list(table.index)
            ),
            hide_index=True,
            height="auto" if len(shares) <= 14 else 16 * 35 + 3,
            column_config={
                **columns,
                "Sample": st.column_config.TextColumn(pinned=True),
            },
        )
        st.caption(
            "Peaks that two samples share, of all peaks that either one has. The "
            "number of copies is not known, so Hardy-Weinberg, FST and heterozygosity "
            "are not calculated for this marker."
        )


def share_color(percent: Any) -> str:
    if pd.isna(percent):
        return ""
    return f"background-color: rgba(35, 128, 90, {max(0.0, percent - 30) / 160:.2f})"


def set_bin_mode(marker: MarkerConfig, mode: str) -> None:
    marker.binning_enabled = mode != NONE
    repeat = marker.repeat_unit or 1
    ladder = marker.active_ladder
    if mode == BY_HAND and ladder is None:
        low = marker.bins[0]
        ladder = Ladder(position=low, name=low, step=repeat, repeat_unit=repeat)
    if ladder:
        marker.ladder = ladder.model_copy(update={"fixed": mode == BY_HAND})


def edit_ladder(marker: MarkerConfig, ladder: Ladder) -> None:
    with st.form(f"bins_{marker.marker_uid}"):
        st.caption(
            "To match names from an earlier study, name one allele and give the size "
            "measured for it. The others follow."
        )
        columns = st.columns([1, 1, 1, 1], vertical_alignment="bottom")
        name = columns[0].number_input("Allele name", value=ladder.name, step=1)
        position = columns[1].number_input(
            "Measured size (bp)", value=ladder.position, step=0.1, format="%.2f"
        )
        step = columns[2].number_input(
            "Distance between bins (bp)",
            value=ladder.step,
            min_value=0.5,
            step=0.01,
            format="%.3f",
        )
        if columns[3].form_submit_button("Use these bins", width="stretch"):
            marker.ladder = ladder.model_copy(
                update={"name": name, "position": position, "step": step}
            )
            changed()
            st.rerun()


def open_clicked(plot_key: str, marker_name: str) -> None:
    points = st.session_state[plot_key]["selection"]["points"]
    if points:
        clicked = points[0]["customdata"]
        sample_id = clicked[0] if isinstance(clicked, (list, tuple)) else clicked
        open_traces(sample_id, marker_name)


def bins_section(marker: MarkerConfig) -> None:
    peaks = marker_peaks(project(), marker, review_threshold())
    if peaks.empty:
        st.info("No peaks in this range yet.")
        return
    plot_key = f"bin_plot_{marker.marker_uid}"
    st.plotly_chart(
        make_bin_figure(peaks, marker, project().config),
        key=plot_key,
        on_select=lambda: open_clicked(plot_key, marker.marker),
        selection_mode="points",
        config={"displayModeBar": False},
    )
    ladder = marker.active_ladder
    if ladder is None:
        st.caption("No bins: alleles are measured sizes, rounded to whole numbers.")
    else:
        st.caption(
            f"Each dot is a peak in one sample; select one to open it. Allele "
            f"{ladder.name} is at {ladder.position:.2f} bp, and bins are "
            f"{ladder.step:.2f} bp apart."
        )
        if ladder.fixed:
            edit_ladder(marker, ladder)
    if stutter := marker.active_stutter:
        st.caption(
            f"Usual stutter: {stutter.shorter.typical:.0%} of the allele's height, one "
            f"repeat shorter. Learned from {stutter.shorter.alleles} alleles. From "
            f"{stutter.shorter.most:.0%}, a peak there counts as unusual."
        )
    summary = allele_summary(peaks, marker)
    if not summary.empty:
        between_bins(summary)
        st.dataframe(summary, hide_index=True)


def between_bins(summary: pd.DataFrame) -> None:
    between = summary[~summary["On a bin"]]
    if len(between):
        names = ", ".join(
            f"{allele} ({count} sample{'s' if count > 1 else ''})"
            for allele, count in zip(between["Allele"], between["Samples"])
        )
        st.warning(
            f"Between the bins: {names}. If these are common, check the repeat length "
            "or the bins."
        )


def pools_overview() -> None:
    """Which markers are in each tube, and which of them can't be told apart."""
    markers, samples = project().markers, project().samples.values()
    clashes = overlapping(markers)
    if clashes:
        pairs = ", ".join(f"{one} and {other}" for one, other in clashes)
        st.warning(
            f"Same dye and overlapping sizes in one tube: {pairs}. Peaks in both "
            "ranges can't be told apart. Change a range, or give them their own pool."
        )
    if not project().pools:
        return
    rows = []
    for pool in [*project().pools, ""]:
        names = [m.marker for m in markers if m.pool == pool]
        files = sum(s.pool == pool for s in samples)
        if pool or names or files:
            rows.append(
                {
                    "Pool": pool or "No pool",
                    "Markers": ", ".join(names) or "None yet",
                    "Files": files,
                }
            )
    st.dataframe(
        pd.DataFrame(rows),
        hide_index=True,
        column_config={
            "Pool": st.column_config.TextColumn(width="small"),
            "Markers": st.column_config.TextColumn(width="large"),
            "Files": st.column_config.NumberColumn(width="small"),
        },
    )


def calling_settings() -> None:
    config = project().config
    with st.popover("Calling settings", icon=":material/tune:"):
        labels = {"Haploid": 1, "Diploid": 2}
        current = next((k for k, v in labels.items() if v == config.ploidy), None)
        chosen = st.radio(
            "Ploidy",
            list(labels),
            index=list(labels).index(current) if current else None,
            horizontal=True,
            key=f"ploidy_{config.ploidy}",
        )
        if chosen and labels[chosen] != config.ploidy:
            note_change()
            set_ploidy(labels[chosen])
            st.rerun()
        height = st.number_input(
            "Minimum peak height",
            min_value=1,
            value=max(1, config.min_peak_height),
            step=100,
            key=f"height_{config.min_peak_height}",
        )
        shortest = st.number_input(
            "Hide peaks below (bp)",
            min_value=0,
            value=config.min_peak_position,
            step=10,
            key=f"shortest_{config.min_peak_position}",
            help="Leftover primers make tall, short peaks that are never alleles. The "
            "trace itself does not change.",
        )
        if (height, shortest) != (config.min_peak_height, config.min_peak_position):
            config.min_peak_height = height
            config.min_peak_position = shortest
            changed()
            st.rerun()


SET_UP, CHECK = "Set up", "Check markers"


def chosen_view() -> str:
    if st.session_state.pop("open_marker_check", False):
        st.session_state["markers_view"] = CHECK
    chosen = st.segmented_control(
        "View",
        [SET_UP, CHECK],
        default=None if "markers_view" in st.session_state else SET_UP,
        required=True,
        key="markers_view",
        label_visibility="collapsed",
        persist_state="session",
    )
    return chosen or SET_UP


def run() -> None:
    markers = project().markers
    if markers and project().called_samples and chosen_view() == CHECK:
        marker_check_section()
        return
    marker = None
    with st.container(horizontal=True, vertical_alignment="center"):
        if markers:
            marker = choose_marker(markers)
        if st.button("Add marker", icon=":material/add:"):
            st.session_state["marker_shown"] = project().add_marker().marker_uid
            changed()
            st.rerun()
        st.space("stretch")
        if st.button("All markers...", icon=":material/table:"):
            marker_table_dialog()
        calling_settings()
        if st.button("Load list", icon=":material/upload_file:"):
            add_files_dialog()
        st.download_button(
            "Save list",
            json.dumps([m.model_dump() for m in markers], indent=2),
            file_name="marker_config.json",
            mime="application/json",
            icon=":material/download:",
            disabled=not markers,
        )
        if marker and st.button(
            "", icon=":material/delete:", help="Delete this marker", key="delete_marker"
        ):
            delete_dialog(marker.marker_uid, marker.marker)
    if marker is None:
        st.info(
            "No markers yet. A marker is one locus: a dye, a size range and a repeat "
            "length. The easiest way to make one is to drag across its peaks in Traces."
        )
        return
    pools_overview()
    edit_marker(marker)
    suggest_section(marker)
    edit_reading(marker)
    if not marker.lists_peaks:
        edit_split_peaks(marker)
    if marker.lists_peaks:
        peak_list_section(marker)
        st.markdown("**Sizes and bins**")
    bins_section(marker)


run()

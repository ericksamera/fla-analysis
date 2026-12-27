"""Set up markers, and check that their bins sit on their peaks."""

import json

import pandas as pd
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from fla_pipeline.analysis.alleles import split_samples
from fla_pipeline.config import MarkerConfig
from fla_pipeline.config.marker_config import SplitPeaks
from fla_pipeline.marker_table import overlapping
from interface.colors import MARKER_DYES
from interface.components.bins import BY_HAND, LEARNED, NONE, bins_section, set_bin_mode
from interface.components.files import add_files_dialog
from interface.components.marker_check import marker_check_section
from interface.components.marker_suggest import (
    problem_of,
    suggest_button,
    suggest_section,
)
from interface.components.peak_list import peak_list_section
from interface.components.tables import marker_table_dialog
from interface.session import (
    marker_changed,
    note_change,
    project,
    read_marker_as,
    set_ploidy,
)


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
            marker_changed()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


def edit_marker(marker: MarkerConfig) -> DeltaGenerator:
    """Every valid change is applied, and genotypes called again, at once.

    Returns the place at the end of the row, for the button that suggests settings.
    """
    uid = marker.marker_uid
    # In a narrow window, streamlit_app.py puts what doesn't fit on a second row.
    with st.container(key="marker-fields"):
        columns = st.columns(
            [24, 16, 15, 15, 14, 24, 17, 26], gap="xsmall", vertical_alignment="bottom"
        )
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
    with columns[6]:
        choose_reading(marker)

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
        marker_changed()
        st.rerun()
    return columns[7]


def choose_reading(marker: MarkerConfig) -> None:
    names = {"genotype": "Genotype", "peaks": "Peak list"}
    chosen = st.selectbox(
        "Read as",
        list(names),
        index=list(names).index(marker.read_as),
        format_func=names.__getitem__,
        key=f"read_as_{marker.marker_uid}_{marker.read_as}",
        help="A genotype has one or two alleles. A peak list has any number, for "
        "polyploids or a repeat found in many places. Switching undoes reviews of "
        "this marker.",
    )
    if chosen != marker.read_as:
        read_marker_as(marker, chosen)
        st.rerun()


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
        marker_changed()
        st.rerun()


def edit_pool_and_list(marker: MarkerConfig) -> None:
    """What only some markers have: a pool, and the most peaks in a list."""
    with st.container(horizontal=True, vertical_alignment="bottom"):
        if marker.lists_peaks:
            most = st.number_input(
                "Most alleles (0: any number)",
                min_value=0,
                value=marker.most_alleles or 0,
                key=f"most_{marker.marker_uid}",
                width=220,
                help="For a polyploid, its ploidy. Samples with more go to review.",
            )
            if (most or None) != marker.most_alleles:
                marker.most_alleles = most or None
                marker_changed()
                st.rerun()
        edit_pool(marker)


def offer_peak_list(marker: MarkerConfig) -> None:
    """If most samples have too many peaks for one diploid locus."""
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
    where = f"Peaks 1 bp apart in {count} sample{'' if count == 1 else 's'}"
    with st.expander(f"{where} · **{SPLIT_CHOICES[marker.split_peaks][0]}**"):
        st.markdown(
            "PCR often adds one extra base to some copies, which splits one allele into "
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
        marker_changed()
        st.rerun()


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
            marker_changed()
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


def list_tools(markers: list[MarkerConfig]) -> None:
    """What is about all markers, or about how all are called."""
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


def run() -> None:
    markers = project().markers
    with st.container(horizontal=True, vertical_alignment="center"):
        view = chosen_view() if markers and project().called_samples else SET_UP
        if view == SET_UP:
            list_tools(markers)
    if view == CHECK:
        marker_check_section()
        return
    with st.container(horizontal=True, vertical_alignment="center"):
        marker = choose_marker(markers) if markers else None
        if st.button("Add marker", icon=":material/add:"):
            st.session_state["marker_shown"] = project().add_marker().marker_uid
            marker_changed()
            st.rerun()
        st.space("stretch")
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
    end_of_row = edit_marker(marker)
    if not suggest_section(marker):
        with end_of_row:
            suggest_button(marker)
    edit_pool_and_list(marker)
    offer_peak_list(marker)
    if not marker.lists_peaks:
        edit_split_peaks(marker)
    if marker.lists_peaks:
        peak_list_section(marker)
        st.markdown("**Sizes and bins**")
    bins_section(marker)


run()

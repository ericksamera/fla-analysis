"""Set up markers, and check that their bins sit on their peaks."""

import json

import pandas as pd
import streamlit as st

from fla_pipeline.analysis.alleles import allele_summary, marker_peaks
from fla_pipeline.config import Ladder, MarkerConfig
from interface.colors import MARKER_DYES
from interface.components.files import add_files_dialog
from interface.plotting.bin_plot import make_bin_figure
from interface.session import (
    note_change,
    open_traces,
    project,
    recall,
    review_threshold,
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
        if height != config.min_peak_height:
            config.min_peak_height = height
            changed()
            st.rerun()


def run() -> None:
    markers = project().markers
    marker = None
    with st.container(horizontal=True, vertical_alignment="center"):
        if markers:
            marker = choose_marker(markers)
        if st.button("Add marker", icon=":material/add:"):
            st.session_state["marker_shown"] = project().add_marker().marker_uid
            changed()
            st.rerun()
        st.space("stretch")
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
    edit_marker(marker)
    bins_section(marker)


run()

"""A marker's bins: how they are set, and how well its peaks sit on them."""

import pandas as pd
import streamlit as st

from fla_pipeline.analysis.alleles import allele_summary, marker_peaks
from fla_pipeline.config import Ladder, MarkerConfig
from interface.plotting.bin_plot import bins_payload
from interface.plotting.component import show_plot
from interface.session import (
    marker_changed,
    open_traces,
    project,
    review_threshold,
)

SEVERAL = 3  # samples
LEARNED, BY_HAND, NONE = "Learned from peaks", "Set by hand", "None"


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
            marker_changed()
            st.rerun()


def bins_section(marker: MarkerConfig) -> None:
    peaks = marker_peaks(project(), marker, review_threshold())
    if peaks.empty:
        st.info("No peaks in this range yet.")
        return
    show_plot(
        bins_payload(peaks, marker, project()),
        key=f"bin_plot_{marker.marker_uid}",
        on_open=lambda sample_id: open_traces(sample_id, marker.marker),
    )
    ladder = marker.active_ladder
    if ladder is None:
        st.caption("No bins: alleles are measured sizes, rounded to whole numbers.")
    else:
        st.caption(
            f"Point at a peak to see its trace, and click to open it. Allele "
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
        st.markdown("**Alleles**")
        on_bin = summary.pop("On a bin")
        if not on_bin.all():
            summary["Note"] = ["" if on else "Between bins" for on in on_bin]
        st.dataframe(summary, hide_index=True, width=760)


def between_bins(summary: pd.DataFrame) -> None:
    """Warn if this is common. A single allele is only named in the table."""
    between = summary[~summary["On a bin"]]
    if between["Samples"].sum() >= SEVERAL:
        names = ", ".join(
            f"{allele} ({count} sample{'s' if count > 1 else ''})"
            for allele, count in zip(between["Allele"], between["Samples"])
        )
        st.warning(f"Between the bins: {names}. Check the repeat length or the bins.")

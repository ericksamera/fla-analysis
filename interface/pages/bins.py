"""Check that every marker's bins sit on its peaks, and adjust them if not."""

import streamlit as st

from fla_pipeline.analysis.alleles import allele_summary, marker_peaks
from fla_pipeline.config import Ladder, MarkerConfig
from fla_pipeline.review import DEFAULT_REVIEW_THRESHOLD
from interface.components.calling import outdated_notice
from interface.components.review_actions import go_to
from interface.plotting.bin_plot import make_bin_figure
from interface.session import project


def open_clicked(plot_key: str, marker_name: str) -> None:
    points = st.session_state[plot_key]["selection"]["points"]
    if points:
        clicked = points[0]["customdata"]
        go_to(
            (clicked[0] if isinstance(clicked, (list, tuple)) else clicked, marker_name)
        )
        st.session_state["open_results"] = True


def bin_settings(marker: MarkerConfig) -> None:
    ladder = marker.active_ladder
    if ladder is None:
        st.info("This marker has no bins, so alleles are rounded to whole sizes.")
        return
    st.caption(
        f"Bins {'were set by hand' if ladder.fixed else 'were learned from the peaks'}: "
        f"allele {ladder.name} is at {ladder.position:.2f} bp, and bins are "
        f"{ladder.step:.2f} bp apart."
    )
    with st.expander("Set bins by hand", expanded=ladder.fixed):
        with st.form(f"bins_{marker.marker_uid}", border=False):
            st.caption(
                "Use this to match names from an earlier study. Name one allele and "
                "give the size measured for it; the others follow."
            )
            columns = st.columns(3)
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
            if st.form_submit_button("Use these bins"):
                marker.ladder = Ladder(
                    name=name,
                    position=position,
                    step=step,
                    repeat_unit=ladder.repeat_unit,
                    fixed=True,
                )
                st.rerun()
        if ladder.fixed and st.button("Learn from the peaks instead"):
            marker.ladder = ladder.model_copy(update={"fixed": False})
            st.rerun()


def run() -> None:
    st.title("Allele Bins")
    markers = {m.marker: m for m in project().markers}
    if not project().calls():
        st.info("No results yet. Run genotype calling in Experiment Setup first.")
        return
    outdated_notice()
    st.markdown(
        "Every peak of one marker, across all samples. Lines are the bins. Dots should "
        "sit on the lines; click one to open that call."
    )
    marker = markers[st.selectbox("Marker", list(markers))]
    threshold = st.session_state.get("review_threshold", DEFAULT_REVIEW_THRESHOLD)
    peaks = marker_peaks(project(), marker, threshold)
    plot_key = f"bin_plot_{marker.marker_uid}"
    st.plotly_chart(
        make_bin_figure(peaks, marker, project().config),
        key=plot_key,
        on_select=lambda: open_clicked(plot_key, marker.marker),
        selection_mode="points",
    )
    bin_settings(marker)
    summary = allele_summary(peaks, marker)
    if not summary.empty:
        between = summary[~summary["On a bin"]]
        if len(between):
            st.warning(
                "Between the bins: "
                + ", ".join(
                    f"{allele} ({count} sample{'s' if count > 1 else ''})"
                    for allele, count in zip(between["Allele"], between["Samples"])
                )
                + ". If these are common, check the repeat length or the bins."
            )
        st.dataframe(summary, hide_index=True)


run()

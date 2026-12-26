"""Look at traces and check calls. The app opens here, and needs no markers."""

import streamlit as st

from fla_pipeline.config.version import __VERSION__
from fla_pipeline.example import example_project
from interface.components.autosave import unsaved_work
from interface.components.files import add_files, empty_pickers, file_pickers
from interface.session import (
    open_project,
    project,
    review_threshold,
    set_notices,
    viewed,
    viewed_gallery,
    views_standard,
)
from interface.viewer.actions import queue, sizing_draft
from interface.viewer.component import gallery, trace_viewer
from interface.viewer.gallery import gallery_payload
from interface.viewer.payload import standard_payload, viewer_payload

STEPS = (
    (
        ":material/insights:",
        "Look at the peaks",
        "Needs only .fsa files. Traces lists every peak with its size and height, and "
        "exports them.",
    ),
    (
        ":material/straighten:",
        "Genotype a range",
        "Drag across the peaks of one locus to call its alleles in every sample. You can "
        "also load a marker list.",
    ),
    (
        ":material/fact_check:",
        "Check the doubtful calls",
        "Each one says why it is in doubt and is shown beside clear samples. Every "
        "correction is recorded.",
    ),
    (
        ":material/scatter_plot:",
        "Compare populations",
        "Genetic distances, FST and Hardy-Weinberg tests, and an export for GenAlEx.",
    ),
)


def open_example() -> None:
    open_project(example_project())
    set_notices(
        [
            "These samples are made up, to try FLAre with. Clear removes them, so that "
            "you can add your own."
        ]
    )


def splash() -> None:
    st.title("FLAre")
    st.markdown("**Fragment analysis, from trace to genotype**")
    unsaved_work()
    with st.container(border=True):
        files = file_pickers("splash")
        st.caption(
            "A saved project (.zip) or a marker list (.json) can be dropped here too. Files "
            "without sizes are sized from their GeneScan 500 or 600 LIZ standard."
        )
    with st.container(horizontal=True, vertical_alignment="center"):
        st.button("Try an example", icon=":material/science:", on_click=open_example)
        st.caption("A made-up plate of 42 samples and six markers, to look around in.")
    if project().markers:
        count = len(project().markers)
        st.success(f"{count} marker{'s' if count > 1 else ''} loaded. Now add samples.")
    if files:
        with st.spinner("Reading the files..."):
            add_files(files)
        empty_pickers()
        st.rerun()
    st.caption(
        "Your files are only held in memory while you work, and are not stored on the "
        "server. Unsaved work is kept in this browser for 14 days and offered here. "
        "Save the project to keep it, or to use it elsewhere."
    )
    for column, (icon, title, text) in zip(st.columns(4), STEPS):
        with column, st.container(border=True, height="stretch"):
            st.markdown(f"{icon} **{title}**")
            st.caption(text)
    st.caption(
        f"[fla-analysis {__VERSION__}](https://github.com/ericksamera/fla-analysis) by "
        "Erick Samera"
    )


def run() -> None:
    if not project().samples:
        splash()
        return
    sample_id, marker = viewed()
    can_undo = bool(st.session_state.get("review_undo"))
    if in_gallery := viewed_gallery():
        gallery(
            gallery_payload(
                project(), in_gallery, sample_id, review_threshold(), can_undo
            )
        )
        return
    if views_standard():
        trace_viewer(standard_payload(project(), sample_id, sizing_draft(sample_id)))
        return
    trace_viewer(
        viewer_payload(
            project(),
            sample_id,
            marker,
            queue(),
            review_threshold(),
            can_undo,
        )
    )


run()

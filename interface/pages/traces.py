"""Look at traces and check calls. The app opens here, and needs no markers."""

from typing import Any

import streamlit as st

from fla_pipeline.config.version import __VERSION__
from fla_pipeline.example import example_project
from interface.colors import dark_mode
from interface.components.autosave import unsaved_work
from interface.components.files import (
    add_files,
    empty_pickers,
    pick_files,
    pick_folder,
)
from interface.components.start_picture import start_picture
from interface.session import (
    open_project,
    project,
    review_threshold,
    viewed,
    viewed_gallery,
    views_standard,
)
from interface.viewer.actions import queue, sizing_draft
from interface.viewer.component import gallery, trace_viewer
from interface.viewer.gallery import gallery_payload
from interface.viewer.payload import standard_payload, viewer_payload

HOME = "https://github.com/ericksamera/fla-analysis"
FEATURES = (
    (
        "insights",
        "Look at the peaks",
        "No markers needed. Every peak has its size and height.",
    ),
    (
        "fact_check",
        "Check the doubtful calls",
        "Each one says why, and is shown beside clear samples.",
    ),
    (
        "scatter_plot",
        "Compare populations",
        "Maps, trees, FST and Hardy-Weinberg tests.",
    ),
)

# One large place to drop files, and a plain button for a folder. Like those in
# streamlit_app.py, these are Streamlit's own test ids: check them after an upgrade.
START_STYLE = """
<style>
.st-key-start {max-width: 1230px; padding-top: 16px}
.st-key-start h1 {padding: 0}
.st-key-start-about p {font-size: 18px}
.st-key-start-features [data-testid='stColumn'] > div {gap: 2px}
.st-key-start [data-testid='stHorizontalBlock'] {flex-wrap: wrap}
.st-key-start-top [data-testid='stColumn'] {min-width: min(100%, 440px)}
.st-key-start-features [data-testid='stColumn'] {min-width: min(100%, 260px)}
.st-key-start-files [data-testid='stFileUploaderDropzone']
  {flex-direction: column; align-items: center; min-height: 0;
   padding: 76px 12px 36px; border: 1.5px dashed #8886}
.st-key-start-files [data-testid='stFileUploader'] {position: relative}
.st-key-start-files [data-testid='stWidgetLabel']
  {position: absolute; z-index: 1; top: 34px; left: 0; right: 0;
   justify-content: center; pointer-events: none}
.st-key-start-files [data-testid='stWidgetLabel'] p
  {font-size: 18px; font-weight: 600}
.st-key-start [data-testid='stFileUploaderDropzoneInstructions'] {display: none}
.st-key-start-folder [data-testid='stFileUploaderDropzone']
  {min-height: 0; padding: 0; border: 0; background: none}
.st-key-start [data-testid='stFileUploaderDropzone'] button p {font-size: 0}
.st-key-start [data-testid='stFileUploaderDropzone'] button p::after
  {font-size: 14px}
.st-key-start-files [data-testid='stFileUploaderDropzone'] button p::after
  {content: 'Choose files'}
.st-key-start-folder [data-testid='stFileUploaderDropzone'] button p::after
  {content: 'Choose a folder'}
/* The first thing to do, unless there is work to continue. */
.st-key-start:not(:has([class*='st-key-continue_'])) .st-key-start-files button
  {color: #fff; border-color: ACCENT; background: ACCENT}
</style>
"""


def open_example() -> None:
    open_project(example_project())


def splash() -> None:
    accent = st.get_option("theme.light.primaryColor")
    st.html(START_STYLE.replace("ACCENT", accent))
    with st.container(key="start"):
        with st.container(key="start-top"):
            left, right = st.columns(2, gap="large", vertical_alignment="center")
        with left:
            st.title("FLAre", anchor=False)
            with st.container(key="start-about"):
                st.caption("Fragment length analysis reporter for microsatellites")
            unsaved_work()
            files = start_files()
        with right:
            st.image(start_picture(dark_mode()), width="stretch")
            st.caption("Drag across a marker once to call it in every sample.")
        st.divider()
        with st.container(key="start-features"):
            for column, (icon, title, text) in zip(st.columns(3), FEATURES):
                column.markdown(f":material/{icon}: **{title}**")
                column.caption(text)
        st.caption(
            "Your files are not stored on the server. Unsaved work stays in this "
            f"browser for 14 days.  \n[FLAre {__VERSION__}]({HOME}) by Erick "
            "Samera"
        )
    if files:
        with st.spinner("Reading the files..."):
            add_files(files)
        empty_pickers()
        st.rerun()


def start_files() -> list[Any]:
    """What was dropped or chosen here, and the example as another way to begin."""
    with st.container(key="start-files"):
        files = pick_files("Drop your .fsa files here", "start")
    with st.container(horizontal=True, vertical_alignment="center"):
        with st.container(key="start-folder", width="content"):
            files += pick_folder("Choose a folder", "start", as_button=True)
        st.button("Try an example", icon=":material/science:", on_click=open_example)
        st.caption("42 made-up samples", width="content")
    st.caption("A saved project or a marker list can be dropped here too.")
    if count := len(project().markers):
        st.success(f"{count} marker{'s' if count > 1 else ''} loaded. Now add samples.")
    return files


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
            | {"pick": st.session_state.get("gallery_pick")}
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

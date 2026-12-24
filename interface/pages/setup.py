import streamlit as st

from interface.components.markers import marker_config_ui
from interface.components.settings import (
    PLOIDY_LABELS,
    global_config_ui,
)
from interface.components.upload import upload_file_ui
from interface.session import forget_review_position, project


def run():
    current = project()
    st.title("Upload FSA Files & Configure Markers")

    upload_col, config_col = st.columns([2, 3])

    with upload_col:
        st.subheader("File Manager")
        upload_file_ui()

    with config_col:
        st.subheader("Marker Configuration")
        markers_valid = marker_config_ui()

    if st.button(
        "Run Genotype Calling",
        type="primary",
        width="stretch",
        disabled=not (
            current.samples
            and current.markers
            and markers_valid
            and current.config.ploidy in PLOIDY_LABELS
        ),
    ):
        with st.spinner("Processing all uploaded samples..."):
            current.call_all()
        forget_review_position()
        st.session_state["open_results"] = True
        st.rerun()
    global_config_ui()


run()

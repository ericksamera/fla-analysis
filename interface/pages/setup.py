import streamlit as st

from fla_pipeline.pipeline import process_sample
from interface.components.markers import marker_config_ui
from interface.components.settings import (
    PLOIDY_LABELS,
    global_config_ui,
    instantiate_global_config,
)
from interface.components.upload import upload_file_ui
from interface.session import run_signature


def call_all_samples() -> None:
    state = st.session_state
    for sample in state.samples.values():
        process_sample(sample, state.config, state.marker_list)
    state["run_signature"] = run_signature(state.config, state.marker_list)
    # Undo snapshots refer to the previous run.
    state.pop("review_undo", None)
    state.pop("review_item", None)
    state["open_results"] = True


def run():
    st.title("Upload FSA Files & Configure Markers")

    upload_col, config_col = st.columns([2, 3])

    with upload_col:
        st.subheader("File Manager")
        upload_file_ui()

    with config_col:
        st.subheader("Marker Configuration")
        markers_valid = marker_config_ui()

    instantiate_global_config()

    if st.button(
        "Run Genotype Calling",
        type="primary",
        width="stretch",
        disabled=not (
            st.session_state.samples
            and st.session_state.marker_list
            and markers_valid
            and st.session_state.config.ploidy in PLOIDY_LABELS
        ),
    ):
        with st.spinner("Processing all uploaded samples..."):
            call_all_samples()
        st.rerun()
    global_config_ui()


run()

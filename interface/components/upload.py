import os
import tempfile

import pandas as pd
import streamlit as st

from fla_pipeline.core.fsa_loader import load_fsa
from fla_pipeline.core.peak_detector import detect_peaks
from fla_pipeline.models.sample import Sample


def save_temp_file(uploaded_file):
    suffix = "." + uploaded_file.name.split(".")[-1]
    temp_file = tempfile.NamedTemporaryFile(delete=False, suffix=suffix)
    temp_file.write(uploaded_file.getvalue())
    temp_file.close()
    return temp_file.name


@st.dialog("Delete all files (and associated samples)?", width="small")
def clear_files_dialog():
    """
    A Streamlit dialog to confirm the deletion of uploaded .fsa or .json files.
    """

    st.text("This cannot be undone.")
    st.text("Are you ready to face the consequences?")

    col_yes, col_no = st.columns(2)

    with col_yes:
        if st.button("Yes", width="stretch"):
            st.session_state.samples = {}
            st.rerun()

    with col_no:
        if st.button("Cancel", type="primary", width="stretch"):
            st.rerun()


@st.dialog("Upload Files", width="small")
def file_upload_dialog():
    uploaded = st.file_uploader(
        "Upload one or more `.fsa` files",
        type=["fsa"],
        accept_multiple_files=True,
    )

    if uploaded:
        updated = False
        for f in uploaded:
            filename_root = os.path.splitext(f.name)[0]
            sample_id = filename_root
            sample_name = filename_root.split("_")[0]

            if sample_id not in st.session_state.samples:
                temp_path = save_temp_file(f)
                sample = Sample(sample_id=sample_id, file_path=temp_path)
                try:
                    sample.fsa_data = load_fsa(temp_path)
                    peak_dict, max_liz, suppressed_peaks = detect_peaks(
                        sample.fsa_data["smap"],
                        sample.fsa_data["channels"],
                        config=st.session_state.config,
                    )
                    sample.suppressed_peaks = suppressed_peaks
                    sample.peaks = peak_dict
                    sample.metadata["max_liz_intensity"] = max_liz
                    sample.metadata["Sample Name"] = sample_name

                    st.session_state.samples[sample_id] = sample
                    updated = True
                except Exception as e:
                    st.error(f"Error processing {f.name}: {e}")

        if updated:
            st.success(f"Uploaded and parsed {len(uploaded)} new file(s).")
            st.rerun()


def show_uploaded_files_table():
    samples = st.session_state.samples
    if not samples:
        st.info("No files uploaded yet.")
        return

    edited = st.data_editor(
        pd.DataFrame(
            [
                {
                    "Filename": f"{sample_id}.fsa",
                    "Sample Name": sample.name,
                    "Delete?": False,
                }
                for sample_id, sample in samples.items()
            ]
        ),
        width="stretch",
        num_rows="fixed",
        column_config={"Filename": st.column_config.Column(disabled=True)},
    )

    kept = {}
    for (sample_id, sample), row in zip(samples.items(), edited.to_dict("records")):
        sample.metadata["Sample Name"] = row["Sample Name"]
        if not row["Delete?"]:
            kept[sample_id] = sample
    if len(kept) < len(samples):
        st.session_state.samples = kept
        st.rerun()


def upload_file_ui():
    if st.session_state.samples:
        col_upload, col_clear = st.columns([6, 1])
        with col_upload:
            if st.button("Upload Files", icon=":material/upload:", width="stretch"):
                file_upload_dialog()
        with col_clear:
            if st.button(
                "",
                help="Delete all files",
                icon=":material/delete_sweep:",
                width="stretch",
                key="clear_uploaded_files",
            ):
                clear_files_dialog()
    else:
        if st.button("Upload Files", icon=":material/upload:", width="stretch"):
            file_upload_dialog()

    show_uploaded_files_table()

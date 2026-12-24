from pathlib import Path

import pandas as pd
import streamlit as st

from fla_pipeline.core.fsa_loader import load_fsa
from fla_pipeline.pipeline import new_sample
from interface.session import forget_review_position, project, set_notices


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
            project().samples = {}
            forget_review_position()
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
        current = project()
        added, unsized = 0, []
        for file in uploaded:
            sample_id = Path(file.name).stem
            if sample_id in current.samples:
                continue
            try:
                trace = load_fsa(file)
                current.samples[sample_id] = new_sample(
                    sample_id, trace, current.config
                )
            except Exception as e:
                st.error(f"Error processing {file.name}: {e}")
                continue
            added += 1
            if not trace.is_sized:
                unsized.append(
                    f"{file.name} has no fragment sizes, so nothing can be called "
                    "from it. Run size calling on it first, then upload it again."
                )
        if added:
            set_notices(unsized)
            st.rerun()


def show_uploaded_files_table():
    samples = project().samples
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
        project().samples = kept
        forget_review_position()
        st.rerun()


def upload_file_ui():
    if project().samples:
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

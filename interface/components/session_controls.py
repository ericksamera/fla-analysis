"""Sidebar controls for saving, loading and restarting a project."""

import json
from typing import BinaryIO

import streamlit as st
from pydantic import ValidationError

from fla_pipeline.config import GlobalConfig
from fla_pipeline.config.checks import explain
from fla_pipeline.project_file import session_json
from interface.session import load_project


def session_export_button() -> None:
    state = st.session_state
    samples = list(state["samples"].values())
    markers = list(state["marker_list"])
    config = state["config"] or GlobalConfig()
    distance_config = state.get("distance_config")

    st.download_button(
        "Export",
        # Built only when clicked, because the traces can be large.
        data=lambda: session_json(samples, markers, config, distance_config),
        file_name="fla_session.json",
        mime="application/json",
        width="stretch",
        disabled=not (samples or markers),
        help="Save the whole project, including traces and reviews",
        on_click=lambda: state.update({"unsaved_reviews": 0}),
    )


def unsaved_reviews_notice() -> None:
    unsaved = st.session_state.get("unsaved_reviews", 0)
    if unsaved:
        st.caption(
            f"{unsaved} review change{'s' if unsaved > 1 else ''} not exported yet. "
            "Export before closing this tab."
        )


def session_import(file: BinaryIO) -> None:
    """Read uploaded session JSON and populate session state."""
    try:
        raw = file.read()
        data = json.loads(raw.decode("utf-8"))
        load_project(data)
        st.success("Session loaded.")
        st.rerun()
    except ValidationError as e:
        st.error("This project has settings that can't be used.")
        st.code(explain(e), language=None)
    except Exception as e:
        st.error(f"Failed to import session: {e}")


def session_import_button() -> None:
    """Show a button to open the session import dialog."""
    if st.button("Import", width="stretch"):
        session_import_dialog()


@st.dialog("Import Session")
def session_import_dialog() -> None:
    """Dialog for uploading a session file."""
    uploaded = st.file_uploader("Upload session JSON", type="json")
    if uploaded:
        session_import(uploaded)


@st.dialog("Restart Session")
def session_restart_dialog() -> None:
    st.error("This will reset the entire app and clear all session state.")
    if st.button("Confirm Restart", type="primary"):
        st.session_state.clear()
        st.rerun()


def session_restart_button() -> None:
    if st.button(
        "",
        key="restart_everything",
        help="Restart and clear everything",
        icon=":material/restart_alt:",
        width="stretch",
    ):
        session_restart_dialog()

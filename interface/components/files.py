"""Getting files in and out: samples, saved projects, marker lists and exports."""

import json
from collections.abc import Sequence
from pathlib import Path
from typing import Any

import streamlit as st
from pydantic import ValidationError

from fla_pipeline.config import MARKER_LIST
from fla_pipeline.config.checks import explain, marker_warnings
from fla_pipeline.core.fsa_loader import load_fsa
from fla_pipeline.export import EXPORTERS
from fla_pipeline.export.tables import peak_table, review_table
from fla_pipeline.pipeline import new_sample
from interface.session import (
    load_project,
    note_change,
    project,
    recall,
    review_threshold,
    set_notices,
)

FILE_TYPES = ["fsa", "json"]


def _read_json(file: Any) -> Any:
    file.seek(0)
    return json.loads(file.read().decode("utf-8"))


def _is_json(file: Any) -> bool:
    return Path(file.name).suffix.lower() == ".json"


def replaces_project(files: Sequence[Any]) -> bool:
    """Whether adding these files would close the project that is open."""
    if not project().samples:
        return False
    for file in filter(_is_json, files):
        try:
            if isinstance(_read_json(file), dict):
                return True
        except ValueError:
            continue
    return False


def add_files(files: Sequence[Any]) -> list[str]:
    """Add samples, open a saved project or load a marker list.

    Returns what went wrong. Files that can be used are added all the same.
    """
    problems: list[str] = []
    before = set(project().samples)
    # A project replaces everything, so open it before adding to it.
    for file in filter(_is_json, files):
        try:
            data = _read_json(file)
            if isinstance(data, dict):
                load_project(data)
                before = set(project().samples)
            else:
                project().markers = MARKER_LIST.validate_python(data)
                problems += marker_warnings(data)
                note_change()
                recall()
        except ValidationError as error:
            problems.append(f"{file.name} has settings that can't be used: ")
            problems += explain(error).splitlines()
        except Exception as error:
            problems.append(f"{file.name} could not be opened: {error}")

    for file in files:
        if Path(file.name).suffix.lower() == ".fsa":
            problems += _add_sample(file)
    added = set(project().samples) - before
    if added:
        note_change()
        project().use_sample_list(only=added)
        st.session_state.pop("roles_dismissed", None)  # new names to look at
    # A project may have been saved before anything was called.
    if added or not project().called_samples:
        recall()
    if problems:
        set_notices([*st.session_state.get("notices", []), *problems])
    return problems


def _add_sample(file: Any) -> list[str]:
    current = project()
    sample_id = Path(file.name).stem
    if sample_id in current.samples:
        return [f"{file.name} is already loaded, so it was skipped."]
    try:
        trace = load_fsa(file)
        current.samples[sample_id] = new_sample(sample_id, trace, current.config)
    except Exception as error:
        return [f"{file.name} could not be read: {error}"]
    if trace.sizing and trace.sizing.problem:
        return [
            f"{file.name}: check the sizing. {trace.sizing.problem} Open it in Traces "
            "and choose Size standard."
        ]
    if not trace.is_sized:
        return [f"{file.name} has no size standard, so nothing can be called from it."]
    return []


def file_pickers(key: str) -> list[Any]:
    """Two drop zones, for files and for a folder of them."""
    nonce = st.session_state.get("files_nonce", 0)
    files_column, folder_column = st.columns([3, 2], gap="medium")
    files = files_column.file_uploader(
        "Drop .fsa files here",
        type=FILE_TYPES,
        accept_multiple_files=True,
        key=f"{key}_files_{nonce}",
    )
    folder = folder_column.file_uploader(
        "Or choose a folder",
        accept_multiple_files="directory",
        key=f"{key}_folder_{nonce}",
    )
    # The rest of a folder is none of our business, other projects included.
    traces = [f for f in folder or [] if Path(f.name).suffix.lower() == ".fsa"]
    return [*(files or []), *traces]


def empty_pickers() -> None:
    st.session_state["files_nonce"] = st.session_state.get("files_nonce", 0) + 1


@st.dialog("Add files", width="medium", on_dismiss=empty_pickers)
def add_files_dialog() -> None:
    files = file_pickers("add")
    st.caption(
        "Traces (.fsa) are added to this session. A marker list (.json) replaces the "
        "markers, and a saved project (.json) replaces everything."
    )
    if replaces_project(files):
        st.warning("This closes the project that is open. Save it first to keep it.")
    if st.button("Add to session", type="primary", disabled=not files):
        with st.spinner("Reading the files..."):
            add_files(files)
        empty_pickers()
        st.rerun()


def save_project_button() -> None:
    unsaved = st.session_state.get("unsaved_changes", 0)
    text = "Save project"
    if unsaved:
        text += f" ({unsaved} change{'s' if unsaved > 1 else ''} not saved yet)"
    st.download_button(
        "",
        # Built only when clicked, because the traces can be large.
        data=project().to_json,
        file_name="fla_session.json",
        mime="application/json",
        icon=":material/save:",
        help=text,
        type="primary" if unsaved else "tertiary",
        key="rail_save",
        on_click=lambda: st.session_state.update({"unsaved_changes": 0}),
    )


@st.dialog("Export", width="small")
def export_dialog() -> None:
    def button(label: str, data: str, name: str, about: str) -> None:
        st.download_button(
            label, data, file_name=name, mime="text/csv", width="stretch", help=about
        )

    current = project()
    peaks = peak_table(list(current.samples.values()), current.markers)
    button("Peaks (CSV)", peaks.to_csv(index=False), "fla_peaks.csv", "All samples")
    calls = current.calls()
    if not calls:
        st.caption("Genotypes can be exported once there is a marker.")
        return
    button(
        "Genotypes (CSV)",
        review_table(calls, review_threshold()).to_csv(index=False),
        "fla_results.csv",
        "Every call, with its status, reviewer and reasons",
    )
    used = current.analysis_calls()
    if not used:
        st.caption(
            f"Peak lists are not genotypes, so there is nothing for "
            f"{', '.join(EXPORTERS)}."
        )
        return
    for name, exporter in EXPORTERS.items():
        button(name, exporter.export(used), exporter.filename, exporter.about)
    genotypes = current.calls_read_as("genotype")
    left_out = sum(bool(c.alleles) for c in genotypes) - sum(
        bool(c.alleles) for c in used
    )
    if left_out:
        st.caption(
            f"{left_out} doubtful call{'s are' if left_out > 1 else ' is'} missing from "
            f"{', '.join(EXPORTERS)} until reviewed."
        )


@st.dialog("Clear session", width="small")
def clear_dialog() -> None:
    st.error("This removes all samples, markers and reviews from the app.")
    if st.session_state.get("unsaved_changes"):
        st.markdown("Some changes are **not saved** yet.")
    with st.container(horizontal=True):
        if st.button("Clear session", type="primary", key="confirm_clear"):
            st.session_state.clear()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()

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
from fla_pipeline.example import EXAMPLE
from fla_pipeline.export import EXPORTERS
from fla_pipeline.export.tables import peak_table, review_table
from fla_pipeline.pipeline import new_sample
from fla_pipeline.project_file import (
    file_name,
    is_project_zip,
    read_zip,
    suggest_name,
    traces_in_zip,
    write_zip,
)
from interface.components.autosave import WAITING, forget_autosave
from interface.session import (
    load_project,
    note_change,
    project,
    recall,
    review_threshold,
    set_notices,
)

MANY_FILES = 400  # about 180 MB of memory, on a server that others use too
FILE_TYPES = ["fsa", "zip", "json"]


def _read_json(file: Any) -> Any:
    file.seek(0)
    return json.loads(file.read().decode("utf-8"))


def _is_json(file: Any) -> bool:
    return Path(file.name).suffix.lower() == ".json"


def _is_zip(file: Any) -> bool:
    return Path(file.name).suffix.lower() == ".zip"


def replaces_project(files: Sequence[Any]) -> bool:
    """Whether adding these files would close the project that is open."""
    if not project().samples:
        return False
    if any(_is_zip(file) and is_project_zip(file) for file in files):
        return True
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
    found: list[Any] = []  # traces from ZIP files
    before = set(project().samples)
    # A project replaces everything, so open it before adding to it.
    for file in files:
        if not (_is_json(file) or _is_zip(file)):
            continue
        try:
            if _is_zip(file) and not is_project_zip(file):
                traces = traces_in_zip(file)
                if not traces:
                    raise ValueError("it holds no project and no .fsa files.")
                found += traces
                continue
            data = read_zip(file) if _is_zip(file) else _read_json(file)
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

    for file in [*files, *found]:
        if Path(file.name).suffix.lower() == ".fsa":
            problems += _add_sample(file)
    added = set(project().samples) - before
    if added and len(project().samples) > MANY_FILES:
        problems.append(
            f"{len(project().samples)} files is a lot for one project in a browser. If "
            "FLAre gets slow, run it on your own computer: "
            "https://github.com/ericksamera/fla-analysis"
        )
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


def pick_files(label: str, key: str) -> list[Any]:
    nonce = st.session_state.get("files_nonce", 0)
    return list(
        st.file_uploader(
            label,
            type=FILE_TYPES,
            accept_multiple_files=True,
            key=f"{key}_files_{nonce}",
        )
    )


def pick_folder(label: str, key: str, as_button: bool = False) -> list[Any]:
    """The traces in a folder. The rest of it is none of our business."""
    nonce = st.session_state.get("files_nonce", 0)
    folder = st.file_uploader(
        label,
        accept_multiple_files="directory",
        key=f"{key}_folder_{nonce}",
        label_visibility="collapsed" if as_button else "visible",
        width=142 if as_button else "stretch",
    )
    return [f for f in folder if Path(f.name).suffix.lower() == ".fsa"]


def empty_pickers() -> None:
    st.session_state["files_nonce"] = st.session_state.get("files_nonce", 0) + 1


@st.dialog("Add files", width="medium", on_dismiss=empty_pickers)
def add_files_dialog() -> None:
    files_column, folder_column = st.columns([3, 2], gap="medium")
    with files_column:
        files = pick_files("Drop .fsa files here", "add")
    with folder_column:
        files += pick_folder("Or choose a folder", "add")
    st.caption(
        "Traces (.fsa, or a ZIP file of them) are added to this session. A marker list "
        "(.json) replaces the markers, and a saved project replaces everything."
    )
    if replaces_project(files):
        st.warning("This closes the project that is open. Save it first to keep it.")
    if st.button("Add to session", type="primary", disabled=not files):
        with st.spinner("Reading the files..."):
            add_files(files)
        empty_pickers()
        st.rerun()


def _saved(name: str) -> None:
    project().name = name
    st.session_state["unsaved_changes"] = 0


def save_project_button(label: str, key: str, name: str, **kwargs: Any) -> bool:
    """Download the project. The file is only made when the button is clicked."""
    current = project()

    def data() -> bytes:
        return write_zip(current)

    return st.download_button(
        label,
        data=data,
        file_name=file_name(name),
        mime="application/zip",
        icon=":material/save:",
        key=key,
        on_click=_saved,
        args=(name,),
        **kwargs,
    )


def name_project() -> str:
    """Ask for a name, starting from the name of the plate."""
    name = st.text_input(
        "Project name", value=project().name or suggest_name(project()), key="name"
    ).strip()
    return name or "FLAre project"


def rail_save() -> None:
    """Save at once if the project has a name, and otherwise ask for one."""
    unsaved = st.session_state.get("unsaved_changes", 0)
    kind: Any = "primary" if unsaved else "tertiary"
    changes = f"{unsaved} change{'' if unsaved == 1 else 's'} not saved yet"
    name = project().name
    if name:
        text = f"Save {file_name(name)}" + (f" ({changes})" if unsaved else "")
        save_project_button("Save", "rail_save", name, type=kind, help=text)
    elif st.button(
        "Save",
        icon=":material/save:",
        type=kind,
        key="rail_save",
        help=changes if unsaved else "Save project",
    ):
        save_dialog()


@st.dialog("Save project", width="small")
def save_dialog() -> None:
    name = name_project()
    if save_project_button(
        "Save project", "dialog_save", name, type="primary", width="stretch"
    ):
        st.rerun()
    st.caption(
        f"Downloads {file_name(name)}, with the traces, markers, genotypes and "
        "reviews. Next time, Save uses this name at once."
    )


@st.dialog("Open project", width="small", on_dismiss=empty_pickers)
def open_dialog() -> None:
    nonce = st.session_state.get("files_nonce", 0)
    file = st.file_uploader(
        "A project saved by FLAre (.zip, or .json from before)",
        type=["zip", "json"],
        key=f"open_{nonce}",
    )
    if file and replaces_project([file]) and st.session_state.get("unsaved_changes"):
        st.warning("The project that is open has changes that are not saved.")
    if st.button("Open", type="primary", disabled=file is None):
        with st.spinner("Opening..."):
            add_files([file])
        empty_pickers()
        st.rerun()


@st.dialog("Export", width="small")
def export_dialog() -> None:
    def file(title: str, about: str, data: str, name: str, more: str = "") -> None:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.markdown(f"**{title}**  \n:small[:gray[{about}]]", width="stretch")
            st.download_button(
                "Download",
                data,
                file_name=name,
                mime="text/csv",
                icon=":material/download:",
                help=more or None,
                key=f"export_{name}",
            )

    current = project()
    name = name_project()
    if save_project_button(
        "Whole project (ZIP)", "export_save", name, type="primary", width="stretch"
    ):
        st.rerun()
    st.caption("Open it in FLAre later, or on another computer.")
    st.caption("Tables for Excel or R")
    calls = current.calls()
    if calls:
        file(
            "Genotypes (CSV)",
            "Every call, with its status, reviewer and reasons",
            review_table(calls, review_threshold()).to_csv(index=False),
            "fla_results.csv",
        )
    peaks = peak_table(list(current.samples.values()), current.markers)
    file(
        "Peaks (CSV)",
        "Every peak above the minimum height, in all samples",
        peaks.to_csv(index=False),
        "fla_peaks.csv",
    )
    if not calls:
        st.caption("Genotypes can be exported once there is a marker.")
        return
    used = current.analysis_calls()
    if not used:
        st.caption(
            f"Peak lists are not genotypes, so there is nothing for "
            f"{', '.join(EXPORTERS)}."
        )
        return
    st.caption("For other programs")
    for name, exporter in EXPORTERS.items():
        file(
            name,
            exporter.purpose,
            exporter.export(used),
            exporter.filename,
            exporter.about,
        )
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
            clear_session()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


def clear_session() -> None:
    forget_autosave()
    waiting = st.session_state.get(WAITING)  # the browser still has to hear
    st.session_state.clear()
    if waiting:
        st.session_state[WAITING] = waiting


def example_note() -> None:
    """Above every page, as long as the example is open."""
    if project().name != EXAMPLE:
        return
    with st.container(
        horizontal=True, vertical_alignment="center", gap="small", key="example-note"
    ):
        st.caption(
            ":material/info: Made-up samples, to try FLAre with.", width="content"
        )
        if st.button("Remove them", type="tertiary"):
            clear_session()
            st.rerun()

"""Dialogs for the two lists of a study: its samples and its markers."""

import pandas as pd
import streamlit as st

from fla_pipeline.marker_table import COLUMNS, edited_markers, to_row
from fla_pipeline.sample_list import match_list, read_sample_list
from interface.colors import MARKER_DYES
from interface.session import note_change, project, recall

MOST_NAMES = 8


def some_names(names: list[str], most: int = MOST_NAMES) -> str:
    more = f" and {len(names) - most} more" if len(names) > most else ""
    return ", ".join(names[:most]) + more


@st.dialog("Sample list", width="medium")
def sample_list_dialog() -> None:
    st.caption(
        "Copy the columns Sample and Population from a spreadsheet and paste them here, "
        "or choose a CSV file. One row for each sample is enough: all its pools and "
        "repeats get the same population. Files you add later get theirs too."
    )
    kept = project().sample_list
    text = st.text_area(
        "Sample and population",
        value=(
            "\n".join(["Sample\tPopulation", *map("\t".join, kept.items())])
            if kept
            else ""
        ),
        placeholder="Sample\tPopulation\nBBM-003\tNorth\nBBM-004\tRiver",
        height=220,
        key="sample_list_text",
    )
    file = st.file_uploader("Or a CSV file", type=["csv", "tsv", "txt"])
    if file:
        text = file.getvalue().decode("utf-8-sig", errors="replace")
    try:
        listed = read_sample_list(text)
    except ValueError as error:
        st.error(str(error))
        listed = {}
    if listed:
        match = match_list(listed, project().samples, project().pools)
        st.markdown(
            f"**{len(match.populations)} of {len(project().samples)} files found in "
            "the list.**"
        )
        if match.not_listed:
            st.warning(f"Not in the list: {some_names(match.not_listed)}.")
        if match.not_loaded:
            st.caption(f"In the list, but not loaded: {some_names(match.not_loaded)}.")
    with st.container(horizontal=True):
        if st.button("Use this list", type="primary", disabled=not listed):
            project().sample_list = listed
            project().use_sample_list()
            note_change()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()


@st.dialog("All markers", width="large")
def marker_table_dialog() -> None:
    st.caption(
        "One row for each marker. Leave Pool empty if the marker is in every tube. To "
        "paste rows from a spreadsheet, with the columns in this order, add a row with "
        "\\+ above the table, select its first cell and paste."
    )
    markers = project().markers
    whole = st.column_config.NumberColumn
    st.data_editor(
        pd.DataFrame([to_row(m) for m in markers], columns=list(COLUMNS)).astype(
            {"Marker": str, "Pool": str, "Dye": str}
        ),
        column_config={
            "Dye": st.column_config.TextColumn(help=", ".join(MARKER_DYES)),
            "From": whole("From (bp)", step=1, min_value=0),
            "To": whole("To (bp)", step=1, min_value=0),
            "Repeat": whole("Repeat (bp)", step=1, min_value=1),
        },
        num_rows="dynamic",
        hide_index=True,
        width="stretch",
        key="marker_table",
    )
    state = st.session_state["marker_table"]
    rows, problems = edited_markers(
        markers,
        state["edited_rows"],
        state["added_rows"],
        state["deleted_rows"],
        MARKER_DYES,
    )
    for problem in problems:
        st.error(problem)
    kept = {id(row.before) for row in rows}
    gone = [m.marker for m in markers if id(m) not in kept]
    if gone and not problems:
        st.warning(f"Removed, with genotypes and reviews: {some_names(gone)}.")
    with st.container(horizontal=True):
        if st.button("Save", type="primary", disabled=bool(problems), key="save_table"):
            project().use_marker_table(rows)
            note_change()
            recall()
            st.rerun()
        if st.button("Cancel"):
            st.rerun()

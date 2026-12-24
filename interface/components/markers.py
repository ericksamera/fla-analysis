import json

import streamlit as st
from pydantic import ValidationError

from fla_pipeline.config import MARKER_LIST, MarkerConfig
from fla_pipeline.config.checks import explain, marker_warnings
from interface.session import forget_review_position, project, set_notices

DYE_CHANNELS = ["6-FAM", "VIC", "NED", "PET"]


@st.dialog("Delete marker?", width="small")
def delete_marker_dialog(marker_uid: str, name: str) -> None:
    st.text(f"{name} and its settings will be removed.")
    if st.button(
        f":red[Delete {name}]",
        key=f"confirm_delete_{marker_uid}",
        icon=":material/delete:",
        width="stretch",
    ):
        project().remove_marker(marker_uid)
        st.rerun()


def rename_marker(marker: MarkerConfig, name: str) -> None:
    old = marker.marker
    project().rename_marker(marker, name)
    item = st.session_state.get("review_item")
    forget_review_position()
    if item and item[1] == old:
        st.session_state["review_item"] = (item[0], name)


@st.dialog("Delete all markers?", width="small")
def clear_markers_dialog():
    st.text("This cannot be undone.")
    st.text("Are you ready to face the consequences?")

    col_yes, col_no = st.columns(2)

    with col_yes:
        if st.button("Yes", width="stretch"):
            project().markers = []
            st.rerun()

    with col_no:
        if st.button("Cancel", type="primary", width="stretch"):
            st.rerun()


@st.dialog("Upload Marker Config", width="large")
def markers_upload_dialog():
    marker_file = st.file_uploader(
        "Upload a marker config (.json)",
        type=["json"],
        accept_multiple_files=False,
    )
    if marker_file:
        try:
            marker_data = json.loads(marker_file.read().decode("utf-8"))
            project().markers = MARKER_LIST.validate_python(marker_data)
            set_notices(marker_warnings(marker_data))
            st.success("Loaded marker config.")
            st.rerun()
        except ValidationError as e:
            st.error("This file has markers that can't be used.")
            st.code(explain(e), language=None)
        except Exception as e:
            st.error(f"Error parsing marker config: {e}")


def marker_config_ui() -> bool:
    """Render the marker editor. Returns False while any marker is invalid."""
    markers = project().markers
    all_valid = True
    taken: set[str] = set()
    col_upload, col_download, col_filename = st.columns([1, 1, 4])

    with col_upload:
        if st.button(
            "",
            width="stretch",
            icon=":material/upload_file:",
            key="upload_markers",
            help="Load markers from a file",
        ):
            markers_upload_dialog()

    with col_filename:
        marker_config_filename = st.text_input(
            "Filename", value="marker_config.json", label_visibility="collapsed"
        )

    with col_download:
        st.download_button(
            label="",
            data=json.dumps([m.model_dump() for m in markers]),
            file_name=marker_config_filename,
            mime="application/json",
            width="stretch",
            key="download_markers",
            help="Save markers to a file",
            icon=(
                ":material/file_download:"
                if bool(markers)
                else ":material/file_download_off:"
            ),
            disabled=not bool(markers),
        )

    with st.container(
        height=300 if markers else "content",
        border=False,
    ):
        for marker in markers:
            uid = marker.marker_uid
            cols = st.columns([4, 4, 3, 4, 4, 2], vertical_alignment="bottom")

            name = cols[0].text_input(
                "Marker", value=marker.marker, key=f"marker_{uid}"
            )
            others = {m.marker for m in markers if m.marker_uid != uid}
            # Results are stored by marker name, so a shared name would lose calls.
            name_valid = bool(name.strip()) and name not in others | taken
            if name_valid and name != marker.marker:
                rename_marker(marker, name)
            elif not name_valid:
                all_valid = False
            taken.add(marker.marker)
            # Keep an unrecognized imported dye visible so it can be corrected.
            channels = list(DYE_CHANNELS)
            if marker.channel not in channels:
                channels.append(marker.channel)
            marker.channel = cols[1].selectbox(
                "Channel",
                channels,
                index=channels.index(marker.channel),
                key=f"channel_{uid}",
            )
            marker.repeat_unit = cols[2].number_input(
                "Repeat",
                min_value=1,
                value=marker.repeat_unit or 1,
                key=f"repeat_{uid}",
            )
            min_bin = cols[3].number_input(
                "Min", min_value=0, value=marker.bins[0], key=f"bmin_{uid}"
            )
            max_bin = cols[4].number_input(
                "Max", min_value=0, value=marker.bins[1], key=f"bmax_{uid}"
            )
            bins_valid = min_bin <= max_bin
            if bins_valid:
                marker.bins = (min_bin, max_bin)
            else:
                all_valid = False

            with cols[5]:
                if st.button(
                    "",
                    key=f"delete_marker_{uid}",
                    help="Delete this marker",
                    icon=":material/delete:",
                    width="stretch",
                ):
                    delete_marker_dialog(uid, marker.marker)

            if not name_valid:
                st.error(
                    f"{name.strip() or 'A marker'}: each marker needs its own name. "
                    f"'{marker.marker}' is kept until this is corrected."
                )

            if not bins_valid:
                st.error(
                    f"{marker.marker}: Min ({min_bin}) is above Max ({max_bin}). "
                    f"The last valid range, {marker.bins[0]}–{marker.bins[1]}, "
                    "is kept until this is corrected."
                )
            if marker.channel not in DYE_CHANNELS:
                st.warning(
                    f"{marker.marker}: unknown dye '{marker.channel}'. "
                    f"Choose one of {', '.join(DYE_CHANNELS)}."
                )

    if not markers:
        columns = [st.container()]
    else:
        columns = st.columns([6, 1])
        if columns[1].button(
            "",
            help="Delete all markers",
            icon=":material/delete_sweep:",
            width="stretch",
            key="clear_markers",
        ):
            clear_markers_dialog()
    if columns[0].button(
        "Add Marker", icon=":material/add_circle_outline:", width="stretch"
    ):
        project().add_marker()
        st.rerun()

    return all_valid

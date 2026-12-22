# File: fla_pipeline/interface/backend/session_io.py

import json
import streamlit as st
from typing import Any, BinaryIO
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.config.session_config import SessionConfig
from fla_pipeline.config import __VERSION__
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.distance_config import DistanceConfig
from fla_pipeline.utils.table_builders import build_genotype_results_df


def _rebuild_marker(marker: Any) -> MarkerConfig:
    """Recreate a marker with the *current* MarkerConfig class, keeping its UID."""
    if not hasattr(marker, "model_dump"):
        return MarkerConfig(**marker)
    data = marker.model_dump()
    uid = getattr(marker, "marker_uid", None)
    if uid:
        data["marker_uid"] = uid
    return MarkerConfig(**data)


def normalize_session_state() -> None:
    """Ensure key session_state entries are the correct object types."""

    if "marker_list" in st.session_state:
        st.session_state["marker_list"] = [
            _rebuild_marker(m) for m in st.session_state["marker_list"]
        ]
    if "config" in st.session_state and isinstance(st.session_state["config"], dict):
        st.session_state["config"] = GlobalConfig(**st.session_state["config"])
    if "distance_config" in st.session_state and isinstance(
        st.session_state["distance_config"], dict
    ):
        st.session_state["distance_config"] = DistanceConfig(
            **st.session_state["distance_config"]
        )


def sanitize_for_json(obj: Any) -> Any:
    """Recursively sanitize any session object for JSON export."""
    if isinstance(obj, (int, float, str, bool)) or obj is None:
        return obj
    elif isinstance(obj, dict):
        return {k: sanitize_for_json(v) for k, v in obj.items()}
    elif isinstance(obj, (list, tuple)):
        return [sanitize_for_json(v) for v in obj]
    elif isinstance(obj, Sample):
        return {"_type": "Sample", "data": obj.to_dict()}
    elif isinstance(obj, GenotypeResult):
        return {"_type": "GenotypeResult", "data": obj.to_dict()}
    elif hasattr(obj, "model_dump"):
        return {"_type": obj.__class__.__name__, "data": obj.model_dump()}
    elif hasattr(obj, "dict"):
        value = obj.dict
        return sanitize_for_json(value() if callable(value) else value)
    return str(obj)


@st.cache_data(show_spinner="Serializing session…")
def serialize_session_cached(
    samples_json: list[dict[str, Any]],
    marker_list_json: list[dict[str, Any]],
    config_json: dict[str, Any],
    distance_config_json: dict[str, Any] | None = None,
) -> dict[str, Any]:
    session_config = SessionConfig.model_validate(
        {
            "version": __VERSION__,
            "samples": samples_json,
            "marker_list": marker_list_json,
            "global_config": config_json,
            "distance_config": distance_config_json,
        }
    )
    return session_config.model_dump()


def serialize_session() -> dict[str, Any]:
    normalize_session_state()
    if st.session_state.get("config") is None:
        st.session_state["config"] = GlobalConfig()

    if "marker_list" not in st.session_state:
        st.session_state["marker_list"] = []

    if "samples" not in st.session_state:
        st.session_state["samples"] = {}

    # Now safe to pull values
    samples = st.session_state["samples"]
    marker_list = st.session_state["marker_list"]
    global_config = st.session_state["config"]
    distance_config = st.session_state.get("distance_config")

    session_config = SessionConfig(
        version=__VERSION__,
        samples=[s.to_dict() for s in samples.values()],
        marker_list=[
            m if isinstance(m, MarkerConfig) else MarkerConfig(**m) for m in marker_list
        ],
        global_config=global_config,
        distance_config=distance_config,
    )
    return session_config.model_dump()


def deserialize_session(data: dict[str, Any]) -> None:
    """Validate a saved session and replace its data and derived UI state."""
    session = SessionConfig.model_validate(data)
    loaded_samples = [Sample.from_dict(item) for item in session.samples]
    samples = {sample.sample_id: sample for sample in loaded_samples}
    genotype_results = build_genotype_results_df(samples)
    uploaded_files = [
        {
            "name": f"{sample.sample_id}.fsa",
            "sample_name": sample.metadata.get("Sample Name", sample.sample_id),
            "path": sample.file_path,
        }
        for sample in loaded_samples
    ]

    st.session_state["samples"] = samples
    st.session_state["marker_list"] = session.marker_list
    st.session_state["config"] = session.global_config
    st.session_state["distance_config"] = session.distance_config
    st.session_state["genotype_results_df"] = genotype_results
    st.session_state["uploaded_files"] = uploaded_files
    st.session_state["selected_sample"] = None
    for key in ("distance_matrix", "distance_debug_log", "included_markers"):
        st.session_state.pop(key, None)


# --- UI Hooks ---


def session_export_button() -> None:
    if st.button(
        "Export", use_container_width=True, disabled=not bool(st.session_state.config)
    ):

        samples_json = [s.to_dict() for s in st.session_state["samples"].values()]
        marker_list_json = [m.model_dump() for m in st.session_state["marker_list"]]
        config_json = st.session_state["config"].model_dump()
        distance_config_json = (
            st.session_state["distance_config"].model_dump()
            if st.session_state.get("distance_config")
            else None
        )

        session_dict = serialize_session_cached(
            samples_json, marker_list_json, config_json, distance_config_json
        )

        st.download_button(
            label="Download",
            data=json.dumps(session_dict, indent=2),
            file_name="fla_session.json",
            mime="application/json",
            use_container_width=True,
        )


def session_import(file: BinaryIO) -> None:
    """Read uploaded session JSON and populate session state."""
    try:
        raw = file.read()
        data = json.loads(raw.decode("utf-8"))
        deserialize_session(data)
        st.success("Session loaded.")
        st.rerun()
    except Exception as e:
        st.error(f"Failed to import session: {e}")


def session_import_button() -> None:
    """Show a button to open the session import dialog."""
    if st.button("Import", use_container_width=True):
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
        type="primary",
        key="restart_everything",
        icon=":material/restart_alt:",
        use_container_width=True,
    ):
        session_restart_dialog()

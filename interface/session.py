"""Everything the app keeps in Streamlit's session state."""

import json
from typing import Any

import streamlit as st

from fla_pipeline.config import DistanceConfig, GlobalConfig, MarkerConfig
from fla_pipeline.config.checks import project_warnings
from fla_pipeline.project_file import SessionConfig

# Values worked out from the current samples, dropped when a project is loaded.
DERIVED_KEYS = (
    "distance_matrix",
    "distance_debug_log",
    "included_markers",
    "distance_signature",
    "run_signature",
    "review_item",
    "review_undo",
    "unsaved_reviews",
)


def initialize_session_state() -> None:
    defaults: dict[str, Any] = {
        "samples": {},  # {sample_id: Sample}
        "marker_list": [],  # list[MarkerConfig]
        "config": None,  # GlobalConfig, created on first use
        "selected_sample": None,  # key into samples
    }
    for key, value in defaults.items():
        st.session_state.setdefault(key, value)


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


def load_project(data: dict[str, Any]) -> None:
    """Validate a saved project, then replace the current one with it."""
    # Build everything first, so a bad file leaves the current project untouched.
    project = SessionConfig.model_validate(data)
    samples = project.load_samples()

    st.session_state["samples"] = samples
    st.session_state["marker_list"] = project.marker_list
    st.session_state["config"] = project.global_config
    st.session_state["distance_config"] = project.distance_config
    st.session_state["selected_sample"] = None
    st.session_state["import_warnings"] = project_warnings(data)
    for key in DERIVED_KEYS:
        st.session_state.pop(key, None)


def show_import_warnings() -> None:
    """Keep warnings about the last imported file on screen until dismissed."""
    warnings = st.session_state.get("import_warnings")
    if warnings:
        st.warning("\n".join(f"- {warning}" for warning in warnings))
        st.button("Dismiss", on_click=st.session_state.pop, args=("import_warnings",))


def run_signature(config: GlobalConfig, markers: list[MarkerConfig]) -> str:
    """Identify the settings behind a set of calls. Marker names do not matter."""
    return json.dumps(
        [config.model_dump(), [m.model_dump(exclude={"marker"}) for m in markers]],
        sort_keys=True,
        default=str,
    )

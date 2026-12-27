"""Streamlit mounts for the trace viewer and the gallery (st.components.v2).

Each is a few files passed inline as one module, so there is no build step. Zooming,
scaling, and choosing peaks or samples happen in the browser. Anything that changes the
project comes back as one `action`; see `actions.py`.
"""

from pathlib import Path
from typing import Any

import streamlit as st

from interface.viewer.actions import handle

_HERE = Path(__file__).parent


def joined(*names: str) -> str:
    """Files of this folder as one."""
    return "\n".join((_HERE / name).read_text(encoding="utf-8") for name in names)


_viewer = st.components.v2.component(
    "flare_trace_viewer",
    css=joined("viewer.css"),
    js=joined(
        "shared.js",
        "save.js",
        "svg.js",
        "viewer.js",
        "drawing.js",
        "figure.js",
        "panels.js",
        "selection.js",
        "export.js",
        "samples.js",
        "standard.js",
    ),
    isolate_styles=False,
)
_gallery = st.components.v2.component(
    "flare_gallery",
    css=joined("viewer.css", "gallery.css"),
    js=joined("shared.js", "gallery.js"),
    isolate_styles=False,
)


def _on_action(key: str) -> None:
    action = st.session_state[key].get("action")
    if action:
        handle(action)


def trace_viewer(payload: dict[str, Any]) -> None:
    _viewer(
        key="trace_viewer",
        data=payload,
        width="stretch",
        height="content",
        on_action_change=lambda: _on_action("trace_viewer"),
    )


def gallery(payload: dict[str, Any]) -> None:
    _gallery(
        key="gallery",
        data=payload,
        width="stretch",
        height="content",
        on_action_change=lambda: _on_action("gallery"),
    )

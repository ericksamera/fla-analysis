"""Streamlit mount for the trace viewer (st.components.v2).

The frontend is `viewer.js`, `standard.js` and `viewer.css`, passed inline as one module,
so there is no build step. Zooming, scaling and choosing peaks happen in the browser. Anything that
changes the project comes back as one `action`; see `actions.py`.
"""

from pathlib import Path
from typing import Any

import streamlit as st

from interface.viewer.actions import handle

KEY = "trace_viewer"
_HERE = Path(__file__).parent

_viewer = st.components.v2.component(
    "flare_trace_viewer",
    css=(_HERE / "viewer.css").read_text(encoding="utf-8"),
    js="\n".join(
        (_HERE / name).read_text(encoding="utf-8")
        for name in ("viewer.js", "standard.js")
    ),
    isolate_styles=False,
)


def _on_action() -> None:
    action = st.session_state[KEY].get("action")
    if action:
        handle(action)


def trace_viewer(payload: dict[str, Any]) -> None:
    _viewer(
        key=KEY,
        data=payload,
        width="stretch",
        height="content",
        on_action_change=_on_action,
    )

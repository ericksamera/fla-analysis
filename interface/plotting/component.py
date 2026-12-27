"""Streamlit mount for our own plots (st.components.v2).

Python only says what is in a plot. The files here draw it, on screen and for a figure
to save, so both always look alike. What can be chosen in it comes back as an action.
"""

from collections.abc import Callable
from pathlib import Path
from typing import Any

import streamlit as st

from interface.viewer.component import joined

_HERE = Path(__file__).parent
_STYLES = ("plots.css",)
_SCRIPTS = ("plot.js", "map.js", "tree.js", "bins.js", "traces.js", "kinds.js")


def _own(names: tuple[str, ...]) -> str:
    return "\n".join((_HERE / name).read_text(encoding="utf-8") for name in names)


_plot = st.components.v2.component(
    "flare_plot",
    css=joined("viewer.css") + _own(_STYLES),
    js=joined("shared.js", "save.js", "svg.js") + _own(_SCRIPTS),
    isolate_styles=False,
)


def show_plot(
    payload: dict[str, Any],
    key: str,
    on_open: Callable[[str], None] | None = None,
    on_compare: Callable[[list[str]], None] | None = None,
) -> None:
    """Draw a payload from this folder.

    `on_open` gets the sample that was clicked, `on_compare` those that were selected.
    """

    def act() -> None:
        action = st.session_state[key].get("action") or {}
        if action.get("type") == "open" and on_open:
            on_open(action["sample"])
        elif action.get("type") == "compare" and on_compare:
            on_compare(action["samples"])

    _plot(
        key=key, data=payload, width="stretch", height="content", on_action_change=act
    )

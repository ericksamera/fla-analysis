"""One color per dye, shared by every plot. None means the text color."""

import streamlit as st

DYES: dict[str, str | None] = {
    "6-FAM": "#2f62d9",
    "VIC": "#23805a",
    "NED": None,
    "PET": "#d63636",
    "LIZ": "#d98a1f",
}
MARKER_DYES = [dye for dye in DYES if dye != "LIZ"]  # LIZ is the size standard
TO_CHECK = "#d97706"


def dark_mode() -> bool:
    return st.context.theme.type == "dark"


def dye_color(dye: str, dark: bool = False) -> str:
    """The dyes are chosen for white, so they are lighter on a dark background.

    `dye` in shared.js does the same for traces.
    """
    color = DYES.get(dye)
    if not color:
        return "#b4b8c4" if dark else "#808495"
    if not dark:
        return color
    parts = (int(color[i : i + 2], 16) for i in (1, 3, 5))
    return "#" + "".join(f"{round(n + (255 - n) * 0.35):02x}" for n in parts)

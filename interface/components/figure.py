"""A button that saves a plot as PNG or SVG, for the plots that Plotly draws."""

from pathlib import Path

import plotly.graph_objects as go
import streamlit as st

from interface.plotting.figure_svg import as_svg
from interface.viewer.component import joined

_button = st.components.v2.component(
    "flare_figure",
    css=joined("viewer.css"),
    js=joined("shared.js", "save.js")
    + Path(__file__).with_suffix(".js").read_text(encoding="utf-8"),
    isolate_styles=False,
)


def figure_button(figure: go.Figure, name: str) -> None:
    """`figure` in the colors for paper, see `as_svg`."""
    _button(key=f"save_{name}", data={"svg": as_svg(figure), "name": name}, width=132)

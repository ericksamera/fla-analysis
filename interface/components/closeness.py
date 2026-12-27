"""How close samples or populations are, as a map or a tree."""

from collections.abc import Callable
from typing import Any

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from streamlit.delta_generator import DeltaGenerator

from fla_pipeline.analysis.distance import Distances, perform_pcoa
from fla_pipeline.analysis.tree import (
    MIN_MARKERS,
    RESAMPLES,
    Node,
    arrange,
    build_tree,
    newick,
)
from fla_pipeline.config.distance_config import TreeMethod
from interface.colors import dark_mode
from interface.components.cite import shown
from interface.components.figure import figure_button
from interface.plotting.population_plots import MIN_SUPPORT, plot_pcoa, plot_tree
from interface.session import open_traces, project, sample_labels, worked_out

MAP, TREE = "Map", "Tree"
FIT, ROOMY = "Fit to screen", "Roomy"
METHODS: dict[TreeMethod, str] = {"nj": "Neighbor joining", "upgma": "UPGMA"}
METHOD_HELP = (
    "Neighbor joining lets some branches change faster than others, and UPGMA assumes "
    "that all change at the same speed."
)
QUICK = 200  # with more samples, branch support takes long enough to ask first


def map_or_tree(key: str) -> str:
    chosen = st.segmented_control(
        "Show",
        [MAP, TREE],
        default=MAP,
        required=True,
        key=f"show_{key}",
        persist_state="session",
        label_visibility="collapsed",
    )
    return chosen or MAP


def chosen_view(key: str) -> str:
    """The same choice, for a page that puts a tree somewhere else than a map."""
    return st.session_state.get(f"show_{key}") or MAP


def tree_method(key: str) -> str:
    """Neighbor joining or UPGMA. The project remembers the last choice."""
    config = project().distance_config
    methods = list(METHODS)
    config.tree_method = st.selectbox(
        "Tree",
        methods,
        index=methods.index(config.tree_method),
        format_func=lambda name: METHODS[name],
        width=170,
        key=f"tree_method_{key}",
        label_visibility="collapsed",
    )
    rows = st.selectbox(
        "Rows",
        [FIT, ROOMY],
        width=140,
        key=f"rows_{key}",
        label_visibility="collapsed",
    )
    st.session_state["roomy_tree"] = rows == ROOMY  # for the tree drawn after this
    return config.tree_method


def tools_at_right() -> DeltaGenerator:
    """Behind the controls of a map or tree, for the button that saves it."""
    return st.container(horizontal=True, horizontal_alignment="right", width="stretch")


def named(matrix: pd.DataFrame, labels: dict[str, str]) -> pd.DataFrame:
    return matrix.rename(index=labels, columns=labels)


def show_closeness(
    distances: Distances,
    view: str,
    key: str,
    tools: DeltaGenerator,
    of_samples: bool = True,
    resample: bool = True,
) -> None:
    """Draw a map or a tree. Selecting a sample in it opens its traces.

    `tools` is where the button goes that saves it.
    """
    names = distances.names
    matrix = distances.matrix
    if view == MAP and len(names) > 1:
        shown("map")
    if of_samples:
        labels = sample_labels(names)
        populations = project().joined().populations
        groups = {sid: populations[sid] for sid in names}
    else:
        labels = groups = {name: name for name in names}
    if not np.isfinite(matrix.to_numpy()).all():
        st.info(
            "Two of the populations have no allele or no marker in common, so this "
            "distance can't be worked out. Nei (1983) can compare populations without "
            "a common allele."
        )
        return
    if view == TREE:
        _show_tree(distances, labels, groups, key, tools, of_samples, resample)
    elif len(names) < 2:
        st.info("A map needs at least two samples.")
    else:
        coordinates, explained = perform_pcoa(matrix)

        def draw(dark: bool) -> go.Figure:
            return plot_pcoa(
                pd.DataFrame(coordinates, index=names),
                labels,
                groups,
                explained.tolist(),
                show_names=not of_samples,
                dark=dark,
            )

        _show_figure(draw, f"map_{key}", tools, of_samples)
        places = len({(round(x, 6), round(y, 6)) for x, y in coordinates})
        if of_samples and places < len(names):
            st.caption(
                f"{len(names)} samples are in {places} places. A larger point holds "
                "more samples that can't be told apart here."
            )


def _show_tree(
    distances: Distances,
    labels: dict[str, str],
    groups: dict[str, str],
    key: str,
    tools: DeltaGenerator,
    of_samples: bool,
    resample: bool,
) -> None:
    what = "samples" if of_samples else "populations"
    if len(labels) < 3:
        st.info(f"A tree needs at least three {what}.")
        return
    method = project().distance_config.tree_method
    enough = resample and len(distances.markers) >= MIN_MARKERS
    identity = [method, distances.markers, distances.matrix.to_numpy().tobytes()]
    asked = st.session_state.get(f"support_{key}") == identity
    support = enough and (len(labels) <= QUICK or asked)

    def work() -> Node:
        return arrange(build_tree(distances, method, RESAMPLES if support else 0))

    with st.spinner("Building the tree..."):
        tree = worked_out(f"tree_{key}", [*identity, support], work)
    roomy = bool(st.session_state.get("roomy_tree"))

    def draw(dark: bool) -> go.Figure:
        return plot_tree(tree, labels, groups, roomy, dark)

    _show_figure(draw, f"tree_{key}", tools, of_samples)
    shown(method)
    if support:
        shown("support")
        text = (
            f"Numbers show how many of {RESAMPLES} trees from resampled markers had "
            f"the same branch. Those below {MIN_SUPPORT} are hidden."
        )
    elif enough:
        text = "Branch support takes a while with this many samples."
    elif resample:
        text = (
            f"There are no numbers for how sure each branch is, because that needs at "
            f"least {MIN_MARKERS} markers and this tree uses {len(distances.markers)}."
        )
    else:
        text = "Peaks of one marker belong together, so branches get no support number."
    st.caption(f"{text} {METHOD_HELP}")
    with st.container(horizontal=True):
        if enough and not support and st.button("Work out branch support"):
            st.session_state[f"support_{key}"] = identity
            st.rerun()
        st.download_button(
            "Save tree (Newick)",
            newick(tree, labels),
            file_name=f"fla_tree_{key}.nwk",
            mime="text/plain",
            icon=":material/download:",
            help="Opens in FigTree, iTOL and R",
            on_click="ignore",
            key=f"newick_{key}",
        )


def _show_figure(
    draw: Callable[[bool], go.Figure],
    key: str,
    tools: DeltaGenerator,
    of_samples: bool,
) -> None:
    """Show a plot, in the colors of the app. Its export is always dark on white."""
    figure = draw(dark_mode())
    # The export button does this better: Plotly would save the app's dark colors.
    config = {"displaylogo": False, "modeBarButtonsToRemove": ["toImage"]}
    with tools:
        figure_button(draw(False), f"fla_{key}")
    if not of_samples:
        st.plotly_chart(figure, key=key, config=config)
        return
    st.plotly_chart(
        figure,
        key=key,
        config=config,
        on_select=lambda: open_point(st.session_state[key]),
        selection_mode="points",
    )
    st.caption("Select a sample to see its traces.")


def open_point(event: Any) -> None:
    """Show the sample that was selected in a map or tree."""
    points = event["selection"]["points"]
    if points:
        chosen = points[0]["customdata"]
        open_traces(chosen[0] if isinstance(chosen, list) else chosen)

"""How close samples or populations are, as a map or a tree."""

from typing import Any, TypeVar

import numpy as np
import pandas as pd
import streamlit as st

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
from fla_pipeline.models.call import Call
from interface.components.cite import shown
from interface.plotting.component import show_plot
from interface.plotting.population_plots import (
    MIN_SUPPORT,
    described,
    map_payload,
    tree_payload,
)
from interface.session import (
    compare_traces,
    open_traces,
    project,
    sample_labels,
    shared_marker,
    worked_out,
)

MAP, TREE = "Map", "Tree"
FIT, ROOMY = "Fit to screen", "Roomy"
METHODS: dict[TreeMethod, str] = {"nj": "Neighbor joining", "upgma": "UPGMA"}
METHOD_HELP = (
    "Neighbor joining lets some branches change faster than others, and UPGMA assumes "
    "that all change at the same speed."
)
Name = TypeVar("Name", bound=str)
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


def choose_metric(place: str, names: dict[Name, str], setting: str) -> Name:
    """A distance, stored as this setting of the project.

    A page can offer the same one in two places, so what counts is the project's.
    """
    config = project().distance_config
    key = f"{setting}_{place}"

    def store() -> None:
        setattr(config, setting, st.session_state[key])

    st.session_state[key] = getattr(config, setting)
    return st.selectbox(
        "Distance",
        list(names),
        format_func=lambda name: names[name],
        width=145,
        key=key,
        on_change=store,
        label_visibility="collapsed",
    )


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


def named(matrix: pd.DataFrame, labels: dict[str, str]) -> pd.DataFrame:
    return matrix.rename(index=labels, columns=labels)


def show_closeness(
    distances: Distances,
    view: str,
    key: str,
    calls: list[Call] | None = None,
    resample: bool = True,
) -> None:
    """Draw a map or a tree of samples with these calls, or else of populations."""
    names = distances.names
    matrix = distances.matrix
    if view == MAP and len(names) > 1:
        shown("map")
    if calls:
        labels = sample_labels(names)
        populations = project().joined().populations
        groups = {sid: populations[sid] for sid in names}
        known = set(names)
        used = [call for call in calls if call.sample_id in known]
        about = described(names, labels, groups, used)
    else:
        labels = {name: name for name in names}
        about = described(names, labels, labels)
    if not np.isfinite(matrix.to_numpy()).all():
        st.info(
            "Two of the populations have no allele or no marker in common, so this "
            "distance can't be worked out. Nei (1983) can compare populations without "
            "a common allele."
        )
        return
    if view == TREE:
        _show_tree(distances, labels, about, key, calls, resample)
    elif len(names) < 2:
        st.info("A map needs at least two samples.")
    else:
        coordinates, explained = perform_pcoa(matrix)
        payload = map_payload(pd.DataFrame(coordinates), explained.tolist(), about)
        _show(payload, f"map_{key}", calls)
        places = len(payload["places"])
        if calls and places < len(names):
            st.caption(
                f"{len(names)} samples are in {places} places. A larger point holds "
                "more samples that can't be told apart here."
            )


def _show_tree(
    distances: Distances,
    labels: dict[str, str],
    about: dict[str, Any],
    key: str,
    calls: list[Call] | None,
    resample: bool,
) -> None:
    what = "samples" if calls else "populations"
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
    _show(tree_payload(tree, about, roomy), f"tree_{key}", calls)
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


def _show(payload: dict[str, Any], key: str, calls: list[Call] | None) -> None:
    """Samples in it can be opened and compared, populations can not."""

    def compare(sample_ids: list[str]) -> None:
        compare_traces(sample_ids, shared_marker(sample_ids, calls or []))

    show_plot({**payload, "file": f"fla_{key}"}, key, open_traces, compare)

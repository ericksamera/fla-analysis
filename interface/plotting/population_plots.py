"""Samples or populations as a map (PCoA) or a tree."""

from collections.abc import Iterable

import pandas as pd
import plotly.graph_objects as go

from fla_pipeline.analysis.tree import Node

COLORS = ["#2f62d9", "#c96a06", "#23805a", "#a23b9c", "#6b7280", "#c0392b"]
# So groups never depend on color alone. Five and six repeat together only after 30.
SYMBOLS = ["circle", "diamond", "square", "triangle-up", "x"]
LINE = "#858994"
LEGEND = dict(orientation="h", y=1.0, yanchor="bottom", x=0, title=None)
ROW = 19  # height of a sample in a tree
MIN_SUPPORT = 50  # percent


def marker_styles(groups: Iterable[str]) -> dict[str, dict]:
    return {
        group: dict(
            color=COLORS[i % len(COLORS)], symbol=SYMBOLS[i % len(SYMBOLS)], size=9
        )
        for i, group in enumerate(sorted(set(groups)))
    }


def plot_pcoa(
    coords: pd.DataFrame,
    labels: dict[str, str],
    groups: dict[str, str],
    show_names: bool = False,
) -> go.Figure:
    """A point per row of `coords`, whose first two columns are the axes."""
    fig = go.Figure()
    for group, style in marker_styles(groups.values()).items():
        names = [name for name in coords.index if groups[name] == group]
        fig.add_scatter(
            x=coords.loc[names].iloc[:, 0],
            y=coords.loc[names].iloc[:, 1],
            mode="markers+text" if show_names else "markers",
            text=[labels[name] for name in names],
            textposition="top center",
            customdata=names,
            name=group,
            marker=style,
            hovertemplate="%{text}<extra></extra>",
            showlegend=not show_names,
        )
    fig.update_layout(
        height=480,
        margin=dict(t=30, b=10, l=10, r=10),
        legend=LEGEND,
        xaxis_title="Axis 1",
        yaxis_title="Axis 2",
    )
    return fig


def plot_tree(tree: Node, labels: dict[str, str], groups: dict[str, str]) -> go.Figure:
    """The tree from left to right, with a branch's support where it starts."""
    nodes = tree.walk()
    depth, height = {id(tree): 0.0}, {}
    for node in nodes:
        for child in node.children:
            depth[id(child)] = depth[id(node)] + child.length
    leaves = [node for node in nodes if not node.children]
    for row, leaf in enumerate(leaves):
        height[id(leaf)] = float(row)
    for node in reversed(nodes):
        if node.children:
            ends = [height[id(child)] for child in node.children]
            height[id(node)] = (min(ends) + max(ends)) / 2

    x: list[float | None] = []
    y: list[float | None] = []
    for node in nodes:
        for child in node.children:
            start, end = depth[id(node)], depth[id(child)]
            x += [start, start, end, None]
            y += [height[id(node)], height[id(child)], height[id(child)], None]
    fig = go.Figure()
    fig.add_scatter(
        x=x,
        y=y,
        mode="lines",
        line=dict(color=LINE, width=1.5),
        hoverinfo="skip",
        showlegend=False,
    )
    styles = marker_styles(groups.values())
    for group, style in styles.items():
        found = [leaf for leaf in leaves if groups[leaf.name] == group]
        fig.add_scatter(
            x=[depth[id(leaf)] for leaf in found],
            y=[height[id(leaf)] for leaf in found],
            mode="markers+text",
            text=[f" {labels[leaf.name]}" for leaf in found],
            textposition="middle right",
            customdata=[leaf.name for leaf in found],
            name=group,
            marker=style,
            hovertemplate=f"%{{text}}, {group}<extra></extra>",
            cliponaxis=False,
            showlegend=len(styles) < len(leaves),
        )
    supported = [n for n in nodes if n.support and round(n.support) >= MIN_SUPPORT]
    for node in supported:
        # Identical samples sit right where their branch starts.
        covered = any(not c.children and c.length < 1e-9 for c in node.children)
        fig.add_annotation(
            x=depth[id(node)],
            y=height[id(node)],
            text=f"{node.support:.0f}",
            showarrow=False,
            xanchor="right",
            yanchor="bottom",
            xshift=-7 if covered else -1,
            font=dict(size=12),
        )
    longest = max(len(labels[leaf.name]) for leaf in leaves)
    fig.update_layout(
        height=max(300, ROW * len(leaves) + 90),
        margin=dict(t=30, b=40, l=10, r=30 + 8 * min(longest, 40)),
        legend=LEGEND,
        xaxis=dict(title="Distance", rangemode="tozero", showgrid=False),
        yaxis=dict(visible=False, range=[len(leaves) - 0.4, -0.6]),
    )
    return fig

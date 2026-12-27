"""Samples or populations as a map (PCoA) or a tree."""

from collections import defaultdict
from collections.abc import Iterable, Sequence

import pandas as pd
import plotly.graph_objects as go

from fla_pipeline.analysis.tree import Node

COLORS = ["#2f62d9", "#c96a06", "#23805a", "#a23b9c", "#6b7280", "#c0392b"]
ON_DARK = ["#7ea2ff", "#f2ae49", "#5bcb93", "#e58be0", "#b3b7c4", "#ff8f88"]
# So groups never depend on color alone. Five and six repeat together only after 30.
SYMBOLS = ["circle", "diamond", "square", "triangle-up", "x"]
# The same as text, for the headings of tables.
SYMBOL_TEXT = dict(zip(SYMBOLS, "●◆■▲✕"))
LINE = "#858994"
LEGEND = dict(orientation="h", y=1.0, yanchor="bottom", x=0, title=None)
# Height of a sample in a tree, in px. Below the lowest, names would overlap.
ROW, LOWEST_ROW = 19, 11
TREE_ROOM = 500  # px for all samples, so that a tree fits on a laptop screen
MIN_SUPPORT = 50  # percent
MOST_NAMES = 10


def marker_styles(groups: Iterable[str], dark: bool = False) -> dict[str, dict]:
    colors = ON_DARK if dark else COLORS
    return {
        group: dict(
            color=colors[i % len(colors)], symbol=SYMBOLS[i % len(SYMBOLS)], size=9
        )
        for i, group in enumerate(sorted(set(groups)))
    }


def with_symbol(name: str, populations: list[str]) -> str:
    """A population as a table's heading, with its symbol on the map if there is one."""
    if len(populations) < 2:
        return name
    return f"{SYMBOL_TEXT[marker_styles(populations)[name]['symbol']]} {name}"


def plot_pcoa(
    coords: pd.DataFrame,
    labels: dict[str, str],
    groups: dict[str, str],
    explained: Sequence[float],
    show_names: bool = False,
    dark: bool = False,
) -> go.Figure:
    """A point per row of `coords`, whose first two columns are the axes.

    With few markers, many samples have the same genotype and so the same place. They get
    one point, which is larger the more there are.
    """
    fig = go.Figure()
    # All groups at a place, because one of them covers the others there.
    places: dict[tuple[float, float], dict[str, list[str]]] = defaultdict(dict)
    for name, x, y in zip(coords.index, coords.iloc[:, 0], coords.iloc[:, 1]):
        here = places[round(x, 6), round(y, 6)]
        here.setdefault(groups[name], []).append(name)
    for group, style in marker_styles(groups.values(), dark).items():
        spots = {place: here[group] for place, here in places.items() if group in here}
        shared = list(spots.values())
        fig.add_scatter(
            x=[x for x, _ in spots],
            y=[y for _, y in spots],
            mode="markers+text" if show_names else "markers",
            text=[labels[names[0]] for names in shared],
            textposition="top center",
            hovertext=[_who(places[place], labels) for place in spots],
            hoverinfo="text",
            customdata=[names[0] for names in shared],
            name=group,
            marker={
                **style,
                "size": [spot_size(len(names)) for names in shared],
                "opacity": 0.9 if dark else 0.75,
                "line": {"width": 1, "color": "#181714" if dark else "#ffffff"},
            },
            showlegend=not show_names,
        )
    first, second = (f" ({share:.1%} of the variation)" for share in explained[:2])
    fig.update_layout(
        height=480,
        margin=dict(t=30, b=10, l=10, r=10),
        legend=LEGEND | {"itemsizing": "constant"},
        xaxis_title=f"Axis 1{first}",
        yaxis_title=f"Axis 2{second}",
    )
    return fig


def spot_size(samples: int) -> float:
    """The area grows with the number of samples, up to a point."""
    return min(30.0, 9 * samples**0.5)


def _who(here: dict[str, list[str]], labels: dict[str, str]) -> str:
    """Every sample in one place, a line for each group."""
    lines = []
    for group, names in sorted(here.items()):
        shown = ", ".join(labels[name] for name in names[:MOST_NAMES])
        if len(names) > MOST_NAMES:
            shown += f" and {len(names) - MOST_NAMES} more"
        lines.append(shown if shown == group else f"{group} ({len(names)}): {shown}")
    return "<br>".join(lines)


def plot_tree(
    tree: Node,
    labels: dict[str, str],
    groups: dict[str, str],
    roomy: bool = False,
    dark: bool = False,
) -> go.Figure:
    """The tree from left to right, with a branch's support where it starts.

    Rows get closer together to fit the screen, unless it should be `roomy`.
    """
    nodes = tree.walk()
    depth, height = {id(tree): 0.0}, {}
    for node in nodes:
        for child in node.children:
            depth[id(child)] = depth[id(node)] + child.length
    leaves = [node for node in nodes if not node.children]
    for row, leaf in enumerate(leaves):
        height[id(leaf)] = float(row)
    space = ROW if roomy else max(LOWEST_ROW, min(ROW, TREE_ROOM / len(leaves)))
    letters = min(12, round(space * 0.85))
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
    styles = marker_styles(groups.values(), dark)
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
            marker=style | {"size": min(9, space * 0.55)},
            textfont={"size": letters},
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
            font=dict(size=letters),
        )
    longest = max(len(labels[leaf.name]) for leaf in leaves)
    fig.update_layout(
        height=max(300, round(space * len(leaves)) + 90),
        margin=dict(t=30, b=40, l=10, r=30 + 8 * min(longest, 40)),
        legend=LEGEND,
        xaxis=dict(title="Distance", rangemode="tozero", showgrid=False),
        yaxis=dict(visible=False, range=[len(leaves) - 0.4, -0.6]),
    )
    return fig

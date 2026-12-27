"""What a map (PCoA) or a tree of samples or populations is given to draw."""

from collections import defaultdict
from collections.abc import Iterable, Sequence
from typing import Any

import pandas as pd

from fla_pipeline.analysis.tree import Node
from fla_pipeline.models.call import Call, short_text

COLORS = ["#2f62d9", "#c96a06", "#23805a", "#a23b9c", "#6b7280", "#c0392b"]
ON_DARK = ["#7ea2ff", "#f2ae49", "#5bcb93", "#e58be0", "#b3b7c4", "#ff8f88"]
# So groups never depend on color alone. Five and six repeat together only after 30.
SYMBOLS = ["circle", "diamond", "square", "triangle", "cross"]
# The same as text, for the headings of tables.
SYMBOL_TEXT = dict(zip(SYMBOLS, "●◆■▲✕"))
# Height of a sample in a tree, in px. Below the lowest, names would overlap.
ROW, LOWEST_ROW = 19, 11
TREE_ROOM = 500  # px for all samples, so that a tree fits on a laptop screen
FEWEST_ROOM = 200  # px, so that a tree of a few populations is not squeezed
MIN_SUPPORT = 50  # percent


def marker_styles(groups: Iterable[str], dark: bool = False) -> dict[str, dict]:
    colors = ON_DARK if dark else COLORS
    return {
        group: {"color": colors[i % len(colors)], "symbol": SYMBOLS[i % len(SYMBOLS)]}
        for i, group in enumerate(sorted(set(groups)))
    }


def with_symbol(name: str, populations: list[str]) -> str:
    """A population as a table's heading, with its symbol on the map if there is one."""
    if len(populations) < 2:
        return name
    return f"{SYMBOL_TEXT[marker_styles(populations)[name]['symbol']]} {name}"


def described(
    names: Sequence[str],
    labels: dict[str, str],
    groups: dict[str, str],
    calls: Iterable[Call] = (),
) -> dict[str, Any]:
    """The samples in a map or tree, with what a card says about each.

    Without `calls` they are populations, which have no card and no traces to open.
    """
    genotypes: dict[str, dict[str, str]] = defaultdict(dict)
    markers: dict[str, None] = {}
    for call in calls:
        genotypes[call.sample_id][call.marker] = short_text(call.result)
        markers[call.marker] = None
    light, dark = marker_styles(groups.values()), marker_styles(groups.values(), True)
    return {
        "ofSamples": bool(markers),
        "groups": [
            {"name": group, **style, "onDark": dark[group]["color"]}
            for group, style in light.items()
        ],
        "markers": list(markers),
        "samples": [
            {
                "id": name,
                "name": labels[name],
                "group": groups[name],
                "genotype": [genotypes[name].get(marker, "") for marker in markers],
            }
            for name in names
        ],
    }


def map_payload(
    coords: pd.DataFrame, explained: Sequence[float], about: dict[str, Any]
) -> dict[str, Any]:
    """A place per different row of `coords`, whose first two columns are the axes.

    With few markers, many samples have the same genotype and so the same place.
    `about` comes from `described`, for the same names in the same order.
    """
    places: dict[tuple[float, float], list[int]] = defaultdict(list)
    for i, (x, y) in enumerate(zip(coords.iloc[:, 0], coords.iloc[:, 1])):
        places[round(float(x), 6), round(float(y), 6)].append(i)
    return {
        **about,
        "kind": "map",
        "axes": [
            f"Axis {i} ({share:.1%} of the variation)"
            for i, share in enumerate(explained[:2], 1)
        ],
        "places": [{"x": x, "y": y, "samples": who} for (x, y), who in places.items()],
    }


def tree_payload(
    tree: Node, about: dict[str, Any], roomy: bool = False
) -> dict[str, Any]:
    """The tree from left to right, with its samples in rows.

    Rows get closer together to fit the screen, unless it should be `roomy`. A branch
    holds the samples from its first to its last row.
    """
    nodes = tree.walk()
    leaves = [node for node in nodes if not node.children]
    index = {sample["id"]: i for i, sample in enumerate(about["samples"])}
    depth = {id(tree): 0.0}
    for node in nodes:
        for child in node.children:
            depth[id(child)] = depth[id(node)] + child.length
    # From the ends back to the start: the first and last row, and the height.
    rows = {id(leaf): (row, row) for row, leaf in enumerate(leaves)}
    height = {id(leaf): float(row) for row, leaf in enumerate(leaves)}
    for node in reversed(nodes):
        if node.children:
            ends = [height[id(child)] for child in node.children]
            height[id(node)] = (min(ends) + max(ends)) / 2
            held = [rows[id(child)] for child in node.children]
            rows[id(node)] = min(a for a, _ in held), max(b for _, b in held)
    branches = []
    for node in nodes:
        for child in node.children:
            support = round(child.support or 0)
            branches.append(
                {
                    "from": depth[id(node)],
                    "to": depth[id(child)],
                    "start": height[id(node)],
                    "row": height[id(child)],
                    "samples": rows[id(child)],
                    "support": support if support >= MIN_SUPPORT else 0,
                    # Identical samples sit right where their branch starts.
                    "covered": any(
                        not c.children and c.length < 1e-9 for c in child.children
                    ),
                }
            )
    count = len(leaves)
    row = ROW if roomy else max(LOWEST_ROW, min(ROW, TREE_ROOM / count))
    few = min(2 * ROW, FEWEST_ROOM / count)
    return {
        **about,
        "kind": "tree",
        "leaves": [
            {"sample": index[leaf.name], "x": depth[id(leaf)]} for leaf in leaves
        ],
        "branches": branches,
        "rowHeight": max(row, few),
    }

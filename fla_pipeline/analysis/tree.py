"""Trees from distances, and how well the markers support each branch."""

import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np
from scipy.cluster.hierarchy import linkage
from scipy.spatial.distance import squareform

from fla_pipeline.analysis.distance import Distances

MIN_MARKERS = 5  # with fewer, resampling them says little
RESAMPLES = 100


@dataclass
class Node:
    length: float = 0.0  # of the branch that leads here
    name: str = ""  # only for a sample or population
    children: list["Node"] = field(default_factory=list)
    support: float | None = None  # percent of resampled trees with this branch

    def walk(self) -> list["Node"]:
        """This node and all below it, each one before its children.

        Trees of similar samples can be too deep for functions that call themselves.
        """
        found, waiting = [], [self]
        while waiting:
            node = waiting.pop()
            found.append(node)
            waiting += reversed(node.children)
        return found


# A tree while it is built: what each new node joins, as (node, branch length). Nodes
# below the number of names are the names themselves. The last one is the top.
Joins = list[list[tuple[int, float]]]


def neighbor_joining(matrix: np.ndarray) -> Joins:
    """Saitou and Nei (1987). Branches have different lengths and there is no root."""
    distances = np.array(matrix, dtype=float)
    nodes = list(range(len(distances)))
    joins: Joins = []
    while len(nodes) > 3:
        n = len(nodes)
        totals = distances.sum(axis=1)
        score = (n - 2) * distances - totals[:, None] - totals
        np.fill_diagonal(score, np.inf)
        i, j = sorted(map(int, divmod(int(score.argmin()), n)))
        gap = distances[i, j]
        first = gap / 2 + (totals[i] - totals[j]) / (2 * (n - 2))
        # A branch can't be shorter than nothing; the other one takes up the rest.
        first = min(max(first, 0.0), gap)
        joins.append([(nodes[i], first), (nodes[j], gap - first)])
        nodes[i] = len(matrix) + len(joins) - 1
        merged = np.maximum(0, (distances[i] + distances[j] - gap) / 2)
        distances[i] = distances[:, i] = merged
        distances[i, i] = 0
        distances = np.delete(np.delete(distances, j, 0), j, 1)
        del nodes[j]
    if len(nodes) == 3:
        a, b, c = distances[0, 1], distances[0, 2], distances[1, 2]
        lengths = [(a + b - c) / 2, (a + c - b) / 2, (b + c - a) / 2]
    else:
        lengths = [distances.max() / 2] * len(nodes)
    joins.append([(node, max(0.0, x)) for node, x in zip(nodes, lengths)])
    return joins


def upgma(matrix: np.ndarray) -> Joins:
    """Average linkage. Every sample ends at the same distance from the root."""
    count = len(matrix)
    heights = [0.0] * count
    joins: Joins = []
    for a, b, distance, _ in linkage(squareform(matrix, checks=False), "average"):
        height = distance / 2
        joins.append([(int(x), max(0.0, height - heights[int(x)])) for x in (a, b)])
        heights.append(height)
    return joins


METHODS = {"nj": neighbor_joining, "upgma": upgma}


def build_tree(distances: Distances, method: str = "nj", resamples: int = 0) -> Node:
    """A tree of at least three names, rooted halfway its two most distant ones."""
    matrix = distances.matrix.to_numpy()
    if len(matrix) < 3 or not np.isfinite(matrix).all():
        raise ValueError("A tree needs three or more names that can all be compared.")
    joins = METHODS[method](matrix)
    seen = _resampled_groups(distances, method, resamples)
    support = {
        group: 100 * times / resamples for group, times in seen.items() if resamples
    }
    if method == "nj":
        return _root_at_middle(joins, distances.names, support)
    return _from_top(joins, distances.names, support)


def _groups(joins: Joins, order: Iterable[int]) -> list[int]:
    """The names below each node, as the bits of a number."""
    below = [1 << int(i) for i in order]
    for joined in joins:
        below.append(sum(below[node] for node, _ in joined))
    return below


def _split(group: int, count: int) -> int:
    """Without a root, a branch only divides names in two. Name it by one side."""
    return ((1 << count) - 1) ^ group if group & 1 else group


def _resampled_groups(distances: Distances, method: str, resamples: int) -> Counter:
    """How often each group of names came back with markers drawn at random."""
    random = np.random.default_rng(0)  # the same data always gives the same answer
    count, markers = len(distances.names), len(distances.markers)
    seen: Counter[int] = Counter()
    for _ in range(resamples):
        weights = np.bincount(random.integers(0, markers, markers), minlength=markers)
        matrix = distances.weighted(weights.astype(float))
        known = np.isfinite(matrix)
        matrix = np.where(known, matrix, 2 * matrix[known].max(initial=0.5))
        # Identical samples are joined in the order they come in. Shuffled, that order
        # gets no support.
        order = random.permutation(count)
        joins = METHODS[method](matrix[np.ix_(order, order)])
        groups = _groups(joins, order)[count:-1]
        seen.update({_split(g, count) for g in groups} if method == "nj" else groups)
    return seen


def _from_top(joins: Joins, names: list[str], support: dict[int, float]) -> Node:
    count = len(names)
    nodes = [Node(name=name) for name in names]
    groups = _groups(joins, range(count))
    for joined, group in zip(joins, groups[count:]):
        for child, length in joined:
            nodes[child].length = length
        children = [nodes[child] for child, _ in joined]
        held = support.get(group, 0.0) if support else None
        nodes.append(Node(children=children, support=held))
    nodes[-1].support = None  # it holds every name
    return nodes[-1]


def _root_at_middle(joins: Joins, names: list[str], support: dict[int, float]) -> Node:
    count = len(names)
    links: list[dict[int, float]] = [{} for _ in range(count + len(joins))]
    for number, joined in enumerate(joins, count):
        for node, length in joined:
            links[number][node] = links[node][number] = length

    def farthest(start: int) -> tuple[int, dict[int, float], dict[int, int]]:
        away, came_from, queue = {start: 0.0}, {start: start}, [start]
        for node in queue:
            for other, length in links[node].items():
                if other not in away:
                    away[other] = away[node] + length
                    came_from[other] = node
                    queue.append(other)
        return max(range(count), key=lambda name: away[name]), away, came_from

    one_end, _, _ = farthest(0)
    node, away, came_from = farthest(one_end)
    half = away[node] / 2
    while away[came_from[node]] > half:
        node = came_from[node]
    above = came_from[node]
    if above == node:  # every name is the same
        return _from_top(joins, names, {})

    groups = _groups(joins, range(count))
    top = Node(children=[Node(away[node] - half), Node(half - away[above])])
    waiting = [(node, above, top.children[0]), (above, node, top.children[1])]
    while waiting:
        number, parent, grown = waiting.pop()
        if number < count:
            grown.name = names[number]
            continue
        if support:
            # Of two linked nodes, the lower number is the one that was joined.
            group = _split(groups[min(number, parent)], count)
            grown.support = support.get(group, 0.0)
        for other, length in links[number].items():
            if other != parent:
                grown.children.append(Node(length))
                waiting.append((other, number, grown.children[-1]))
    # Both sides of the root are one branch, so its support is given once. A branch to
    # a single name needs none.
    top.children[1].support = None
    if not top.children[1].children:
        top.children[0].support = None
    return top


def arrange(top: Node) -> Node:
    """Put the smaller branch first, which makes a tree easier to read."""
    sizes: dict[int, int] = {}
    for node in reversed(top.walk()):
        sizes[id(node)] = sum(sizes[id(c)] for c in node.children) or 1
        node.children.sort(key=lambda child: sizes[id(child)])
    return top


def newick(top: Node, labels: dict[str, str]) -> str:
    """The tree in the format other programs open (FigTree, iTOL, ape)."""
    texts: dict[int, str] = {}
    for node in reversed(top.walk()):
        if node.children:
            text = f"({','.join(texts[id(child)] for child in node.children)})"
            text += "" if node.support is None else f"{node.support:.0f}"
        else:
            text = labels.get(node.name, node.name)
            if not re.fullmatch(r"[\w.-]+", text):
                text = "'" + text.replace("'", "''") + "'"
        texts[id(node)] = text + ("" if node is top else f":{node.length:.6f}")
    return texts[id(top)] + ";"

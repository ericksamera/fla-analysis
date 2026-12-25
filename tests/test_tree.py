"""Trees. Reference numbers are from ape in R."""

import re

import numpy as np
import pytest
from reference import reference_calls

from fla_pipeline.analysis.distance import Distances, population_distances
from fla_pipeline.analysis.tree import Node, arrange, build_tree, newick


def fixed(matrix: np.ndarray, markers: int = 1) -> Distances:
    names = [f"s{i}" for i in range(len(matrix))]
    return Distances(names, ["M"] * markers, lambda weights: matrix)


def leaves(node: Node) -> list[str]:
    return sorted(n.name for n in node.walk() if not n.children)


def path_lengths(tree: Node) -> dict[tuple[str, str], float]:
    """How far apart every two names are along the branches."""
    found = {}

    def visit(node: Node) -> dict[str, float]:
        if not node.children:
            return {node.name: node.length}
        sides = [visit(child) for child in node.children]
        for i, one in enumerate(sides):
            for other in sides[:i]:
                for a in one:
                    for b in other:
                        found[min(a, b), max(a, b)] = one[a] + other[b]
        return {n: x + node.length for side in sides for n, x in side.items()}

    visit(tree)
    return found


@pytest.mark.parametrize(
    ("method", "expected"),
    [
        (
            "nj",
            [0.72125437, 0.23721827, 0.47661428, 0.7416414, 0.51968246, 0.49700131],
        ),
        (
            "upgma",
            [0.66085941, 0.23721827, 0.48680779, 0.66085941, 0.66085941, 0.48680779],
        ),
    ],
)
def test_trees_match_ape(method: str, expected: list[float]) -> None:
    tree = build_tree(population_distances(reference_calls(), "nei_1983"), method)
    lengths = path_lengths(tree)

    assert [lengths[pair] for pair in sorted(lengths)] == pytest.approx(
        expected, abs=1e-6
    )
    # Rooted halfway between the two most distant names.
    depths = sorted(
        side.length + max(path_from(side).values()) for side in tree.children
    )
    assert depths[0] == pytest.approx(depths[1])


def path_from(top: Node) -> dict[str, float]:
    found, waiting = {}, [(top, 0.0)]
    while waiting:
        node, away = waiting.pop()
        if not node.children:
            found[node.name] = away
        waiting += [(child, away + child.length) for child in node.children]
    return found


def test_neighbor_joining_recovers_a_known_tree() -> None:
    # ((s0:1,s1:4):2,(s2:3,s3:1):1,s4:6), where UPGMA would be misled by s1.
    away = {
        (0, 1): 5, (0, 2): 7, (0, 3): 5, (0, 4): 9, (1, 2): 10,
        (1, 3): 8, (1, 4): 12, (2, 3): 4, (2, 4): 10, (3, 4): 8,
    }  # fmt: skip
    matrix = np.zeros((5, 5))
    for (i, j), length in away.items():
        matrix[i, j] = matrix[j, i] = length

    lengths = path_lengths(build_tree(fixed(matrix)))
    assert lengths == pytest.approx(
        {(f"s{i}", f"s{j}"): x for (i, j), x in away.items()}
    )


def test_no_branch_is_shorter_than_nothing() -> None:
    # Here ape gives Coast a branch of -0.045.
    tree = build_tree(population_distances(reference_calls(), "nei_1972"))
    assert all(node.length >= 0 for node in tree.walk())


def two_groups(weights: np.ndarray) -> np.ndarray:
    """Every marker separates the first three names from the last three."""
    side = np.arange(6) < 3
    matrix = np.where(side[:, None] == side, 0.0, 1.0)
    return matrix


@pytest.mark.parametrize("method", ["nj", "upgma"])
def test_support_is_high_for_real_groups_and_not_for_identical_samples(
    method: str,
) -> None:
    names = ["a1", "a2", "a3", "b1", "b2", "b3"]
    tree = build_tree(Distances(names, ["M"] * 8, two_groups), method, 100)

    support = {
        tuple(leaves(node)): node.support
        for node in tree.walk()
        if node.children and node.support is not None
    }
    groups = [support.get(("a1", "a2", "a3")), support.get(("b1", "b2", "b3"))]
    assert 100 in groups
    within = [value for group, value in support.items() if len(group) == 2]
    # The order of three identical samples is down to chance.
    assert within and max(within) < 60


def test_no_support_without_resampling() -> None:
    tree = build_tree(population_distances(reference_calls(), "nei_1983"))
    assert all(node.support is None for node in tree.walk())


def test_identical_samples_and_large_chains() -> None:
    same = build_tree(fixed(np.zeros((4, 4))))
    assert leaves(same) == ["s0", "s1", "s2", "s3"]

    # A tree as deep as it can be, which must not run out of stack.
    place = 1.5 ** np.minimum(np.arange(1500), 60) + np.arange(1500)
    for method in ("nj", "upgma"):
        tree = arrange(build_tree(fixed(np.abs(place[:, None] - place)), method))
        assert len(leaves(tree)) == 1500
        assert newick(tree, {}).count("(") == newick(tree, {}).count(")")


@pytest.mark.parametrize("matrix", [np.zeros((2, 2)), np.full((3, 3), np.inf)])
def test_too_little_to_build_a_tree(matrix: np.ndarray) -> None:
    with pytest.raises(ValueError, match="three or more"):
        build_tree(fixed(matrix))


def test_newick_keeps_names_that_need_quotes() -> None:
    top = Node(
        children=[
            Node(0.5, children=[Node(1, "a"), Node(2, "b")], support=87.4),
            Node(1.5, "c"),
        ]
    )
    text = newick(top, {"a": "Tree 1", "b": "O'Hara"})

    assert text == "(('Tree 1':1.000000,'O''Hara':2.000000)87:0.500000,c:1.500000);"
    assert re.fullmatch(r"\(.*\);", text)

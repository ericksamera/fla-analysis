"""Maps and trees as figures for a paper, and their colors on screen."""

import re
from xml.etree import ElementTree

import pandas as pd
import pytest

from fla_pipeline.analysis.tree import Node
from interface.colors import DYES, dye_color
from interface.plotting.figure_svg import WIDTH, as_svg, ticks
from interface.plotting.population_plots import (
    LOWEST_ROW,
    ON_DARK,
    ROW,
    plot_pcoa,
    plot_tree,
)

GROUPS = {f"s{i}": f"Population {i % 7} <&>" for i in range(40)}
LABELS = {name: name.upper() for name in GROUPS}


def texts(svg: str) -> list[str]:
    root = ElementTree.fromstring(svg)
    for element in root.iter("{http://www.w3.org/2000/svg}text"):
        assert 0 <= float(element.attrib["x"]) <= WIDTH
    return [e.text or "" for e in root.iter("{http://www.w3.org/2000/svg}text")]


def star(names: list[str]) -> Node:
    leaves = [Node(0.1 + i / 100, name) for i, name in enumerate(names)]
    return Node(children=[Node(0.1, children=leaves[:2], support=88), *leaves[2:]])


def test_a_map_is_drawn_whole_and_on_white() -> None:
    places = pd.DataFrame(
        [[i / 40, (i * 7 % 40) / 40] for i in range(40)], index=list(GROUPS)
    )
    figure = plot_pcoa(places, LABELS, GROUPS, [0.3, 0.2])
    svg = as_svg(figure)
    shown = texts(svg)
    assert "Axis 1 (30.0% of the variation)" in shown
    assert {"Population 0 <&>", "Population 6 <&>"} <= set(shown)
    assert not any(color in svg for color in ON_DARK)
    assert ON_DARK[0] in str(plot_pcoa(places, LABELS, GROUPS, [0.3, 0.2], dark=True))


def test_a_tree_has_every_name_and_fits_the_screen() -> None:
    names = list(GROUPS)
    tree = star(names)
    figure = plot_tree(tree, LABELS, GROUPS)
    assert {*LABELS.values(), "88", "Distance"} <= set(texts(as_svg(figure)))
    assert figure.layout.height < plot_tree(tree, LABELS, GROUPS, True).layout.height
    assert figure.layout.height <= 660

    few = star(names[:5])
    assert plot_tree(few, LABELS, GROUPS) == plot_tree(few, LABELS, GROUPS, True)
    many = {f"m{i}": "A" for i in range(300)}
    height = plot_tree(star(list(many)), {n: n for n in many}, many).layout.height
    assert height == 300 * LOWEST_ROW + 90 < 300 * ROW


def test_ticks_are_round_and_inside() -> None:
    assert ticks(-0.42, 0.31) == [-0.4, -0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3]
    assert ticks(0, 0.07) == pytest.approx([i / 100 for i in range(8)])
    assert "-0" not in {f"{value:g}" for value in ticks(-1, 1)}


def test_dyes_are_lighter_on_a_dark_background() -> None:
    for dye in DYES:
        light, dark = dye_color(dye), dye_color(dye, dark=True)
        assert re.fullmatch("#[0-9a-f]{6}", dark)
        assert int(dark[1:3], 16) + int(dark[3:5], 16) > int(light[1:3], 16) + int(
            light[3:5], 16
        )

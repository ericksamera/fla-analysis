"""What our own plots are given to draw, and what happens when one is clicked."""

import json
import re
from pathlib import Path
from typing import Any

import pytest
import streamlit as st
from helpers import make_marker, open_page, plots, traced_sample

from fla_pipeline.analysis.alleles import marker_peaks
from fla_pipeline.analysis.tree import Node
from fla_pipeline.config import MarkerConfig
from fla_pipeline.example import example_project
from fla_pipeline.models.call import genotype_text
from fla_pipeline.project import Project
from interface import session
from interface.colors import DYES, dye_color
from interface.plotting import component
from interface.plotting.bin_plot import MOST_POINTS, bins_payload
from interface.plotting.compare_plot import traces_payload
from interface.plotting.population_plots import (
    COLORS,
    LOWEST_ROW,
    ON_DARK,
    ROW,
    SYMBOLS,
    described,
    tree_payload,
)


def star(names: list[str]) -> Node:
    leaves = [Node(0.1 + i / 100, name) for i, name in enumerate(names)]
    return Node(children=[Node(0.1, children=leaves[:2], support=88), *leaves[2:]])


def drawn(names: list[str], roomy: bool = False) -> dict[str, Any]:
    labels = {name: name.upper() for name in names}
    groups = dict.fromkeys(names, "North")
    return tree_payload(star(names), described(names, labels, groups), roomy)


def called(markers: list[MarkerConfig] | None = None) -> Project:
    """Two samples near each other, and one with an allele far from the rest."""
    heights = {
        "a": {104.0: 9000, 110.0: 8000},
        "b": {104.0: 9000},
        "c": {106.0: 7000, 110.0: 6000},
    }
    samples = {name: traced_sample(name, peaks) for name, peaks in heights.items()}
    project = Project(samples, markers or [make_marker()])
    project.call_all()
    return project


def test_a_branch_holds_the_samples_after_it() -> None:
    plot = drawn(["a", "b", "c", "d"])
    order = [plot["samples"][leaf["sample"]]["name"] for leaf in plot["leaves"]]
    (branch,) = [b for b in plot["branches"] if b["support"]]
    first, last = branch["samples"]
    assert branch["support"] == 88
    assert set(order[first : last + 1]) == {"A", "B"}
    assert branch["row"] == (first + last) / 2
    ends = [b for b in plot["branches"] if b["samples"][0] == b["samples"][1]]
    assert sorted(b["samples"][0] for b in ends) == [0, 1, 2, 3]


def test_a_tree_fits_the_screen_unless_names_would_overlap() -> None:
    names = [f"s{i}" for i in range(300)]
    assert drawn(names[:40])["rowHeight"] * 40 <= 500
    assert drawn(names[:40], roomy=True)["rowHeight"] == ROW
    assert drawn(names)["rowHeight"] == LOWEST_ROW
    assert drawn(names[:4])["rowHeight"] > ROW


def test_the_card_of_a_sample_has_its_genotypes() -> None:
    project = called()
    calls = project.analysis_calls()
    labels = {name: name for name in "abc"}
    about = described(list("abc"), labels, {"a": "N", "b": "S", "c": "N"}, calls)
    assert about["ofSamples"] and about["markers"] == ["A"]
    expected = {c.sample_id: genotype_text(c.alleles) for c in calls}
    assert {s["id"]: s["genotype"] for s in about["samples"]} == {
        name: [genotype] for name, genotype in expected.items()
    }
    assert [g["color"] for g in about["groups"]] == COLORS[:2]
    assert [g["onDark"] for g in about["groups"]] == ON_DARK[:2]
    assert not described(["N"], {"N": "N"}, {"N": "N"})["ofSamples"]


def test_bins_have_every_peak_and_count_each_sample_once() -> None:
    project = called()
    marker = project.markers[0]
    plot = bins_payload(marker_peaks(project, marker), marker, project)
    counts = {b["name"]: b["samples"] for b in plot["bins"] if b["samples"]}
    assert sorted(counts.values()) == [1, 2, 2]  # b has the same allele twice
    assert {p["state"] for p in plot["peaks"]} <= {"called", "check", "other"}
    json.dumps(plot)

    for sample in plot["samples"]:
        assert len(sample["y"]) <= MOST_POINTS
        tallest = max(
            p["height"] for p in plot["peaks"] if plot["samples"][p["sample"]] is sample
        )
        assert max(sample["y"]) == pytest.approx(tallest, rel=0.02)


def test_a_small_trace_has_its_peaks_where_they_were_measured() -> None:
    project = called([make_marker(bins=(82, 128))])
    marker = project.markers[0]
    plot = bins_payload(marker_peaks(project, marker), marker, project)
    b = next(s for s in plot["samples"] if s["id"] == "b")
    step = (b["to"] - b["from"]) / (len(b["y"]) - 1)
    top = b["from"] + b["y"].index(max(b["y"])) * step
    assert top == pytest.approx(104, abs=0.2)


def test_compared_traces_have_the_same_sizes_and_their_called_peaks() -> None:
    project = called()
    plot = traces_payload(project, {"a": "a: 1", "b": "b: 2"}, project.markers[0])
    assert [row["title"] for row in plot["rows"]] == ["a: 1", "b: 2"]
    assert [len(row["peaks"]) for row in plot["rows"]] == [2, 1]
    low, high = plot["range"]
    for row in plot["rows"]:
        assert len(row["x"]) == len(row["y"]) > 0
        assert low <= row["x"][0] and row["x"][-1] <= high
    project.samples["a"].trace = None
    assert traces_payload(project, {"a": "a"}, project.markers[0])["rows"][0]["x"] == []
    json.dumps(plot)


@pytest.fixture
def clicks(monkeypatch: pytest.MonkeyPatch) -> Any:
    """Draws a plot, then answers with an action like the browser does."""
    state: dict[str, Any] = {}
    given: dict[str, Any] = {}
    monkeypatch.setattr(st, "session_state", state)
    monkeypatch.setattr(component, "_plot", lambda **values: given.update(values))

    def click(action: dict[str, Any] | None, **handlers: Any) -> None:
        component.show_plot({"kind": "map"}, "p", **handlers)
        state["p"] = {"action": action}
        given["on_action_change"]()

    return click


def test_clicks_reach_the_page(clicks: Any) -> None:
    found: list[Any] = []
    both = {"on_open": found.append, "on_compare": found.append}
    clicks({"type": "open", "sample": "a"}, **both)
    clicks({"type": "compare", "samples": ["a", "b"]}, **both)
    clicks(None, **both)
    clicks({"type": "open", "sample": "a"})  # a plot that opens nothing
    assert found == ["a", ["a", "b"]]


def test_samples_are_compared_at_a_marker_they_share(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    project = example_project()
    calls = [c for c in project.analysis_calls() if c.alleles]
    monkeypatch.setattr(session, "project", lambda: project)
    first, second = list(dict.fromkeys(c.sample_id for c in calls))[:2]
    names = [m.marker for m in project.markers]
    one = [c for c in calls if (c.sample_id, c.marker) != (first, names[0])]
    assert session.shared_marker([first, second], calls) == names[0]
    assert session.shared_marker([first, second], one) == names[1]


def test_results_draw_samples_and_populations() -> None:
    app = open_page("results", project=example_project())
    (plot,) = plots(app)
    assert plot["kind"] == "map" and plot["ofSamples"] and plot["file"]
    assert len(plot["samples"]) == sum(len(p["samples"]) for p in plot["places"])


def test_every_script_is_loaded_and_draws_what_python_names() -> None:
    folder = Path(component.__file__).parent
    scripts = {p.name: p.read_text(encoding="utf-8") for p in folder.glob("*.js")}
    assert set(scripts) == set(component._SCRIPTS)
    kinds = re.findall(r"^  (\w+): mount", scripts["kinds.js"], re.MULTILINE)
    named = [
        re.findall(r'"kind": "(\w+)"', path.read_text(encoding="utf-8"))
        for path in folder.glob("*.py")
    ]
    assert sorted(kinds) == sorted(sum(named, []))
    # A circle is drawn if no other symbol fits.
    assert all(f'kind === "{name}"' in scripts["plot.js"] for name in SYMBOLS[1:])


def test_dyes_are_lighter_on_a_dark_background() -> None:
    for dye in DYES:
        light, dark = dye_color(dye), dye_color(dye, dark=True)
        assert re.fullmatch("#[0-9a-f]{6}", dark)
        assert int(dark[1:3], 16) + int(dark[3:5], 16) > int(light[1:3], 16) + int(
            light[3:5], 16
        )

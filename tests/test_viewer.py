"""What the trace viewer is sent, and what happens when it sends something back."""

import json
import re
from collections.abc import Iterator
from pathlib import Path
from typing import Any
from unittest.mock import patch

import numpy as np
import pytest
from helpers import make_marker, results_of, traced_sample

from fla_pipeline import review
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project
from interface import session
from interface.viewer import component
from interface.viewer.actions import handle, queue
from interface.viewer.payload import viewer_payload

State = dict[str, Any]


@pytest.fixture
def state() -> Iterator[State]:
    project = Project(
        {
            "clean": traced_sample("clean", {100: 9_000, 110: 8_500}),
            "stutter": traced_sample("stutter", {100: 9_000, 98: 6_500}),
            "empty": traced_sample("empty", {}),
        },
        [make_marker(bins=(90, 120))],
    )
    project.call_all()
    values: State = {"project": project, "reviewer": "Ana"}
    with patch.object(session.st, "session_state", values):
        yield values


def alleles(state: State, name: str) -> list[int]:
    return results_of(state["project"].samples[name])["A"].alleles


def decide(name: str, chosen: list[int]) -> None:
    handle({"type": "review", "sample": name, "marker": "A", "alleles": chosen})


def test_checking_moves_through_the_doubtful_calls(state: State) -> None:
    assert queue() == [("empty", "A"), ("stutter", "A")]
    handle({"type": "next"})
    assert session.viewed() == ("empty", "A")

    decide("empty", [])
    assert session.viewed() == ("stutter", "A")
    history = results_of(state["project"].samples["empty"])["A"].review_history
    assert history[0]["reviewer"] == "Ana"

    decide("stutter", [100, 98])
    assert alleles(state, "stutter") == [98, 100]
    assert queue() == []
    assert state["unsaved_changes"] == 2

    handle({"type": "undo"})
    assert alleles(state, "stutter") == [100, 100]
    assert session.viewed() == ("stutter", "A")


def test_reviewing_a_good_call_stays_on_it(state: State) -> None:
    handle({"type": "go", "sample": "clean", "marker": "A"})
    decide("clean", [100, 100])
    assert session.viewed() == ("clean", "A")
    handle({"type": "reset", "sample": "clean", "marker": "A"})
    assert alleles(state, "clean") == [100, 110]


def test_a_review_needs_the_right_number_of_alleles(state: State) -> None:
    decide("stutter", [98, 100, 102])
    assert alleles(state, "stutter") == [100, 100]
    assert "2 alleles" in state["notices"][0]


def test_stepping_keeps_the_marker_and_wraps(state: State) -> None:
    handle({"type": "go", "sample": "clean", "marker": "A"})
    handle({"type": "step", "by": -1})
    assert session.viewed() == ("empty", "A")
    handle({"type": "step", "by": 1})
    assert session.viewed() == ("clean", "A")


def test_a_range_becomes_a_marker_called_in_every_sample(state: State) -> None:
    range_ = {"dye": "VIC", "low": 105, "high": 115, "repeat": 2}
    handle({"type": "genotype", "name": "B", **range_})
    assert session.viewed() == ("clean", "B")
    assert all("B" in results_of(s) for s in state["project"].samples.values())

    for bad in ({"name": "B"}, {"name": "C", "low": 120}):
        handle({"type": "genotype", **range_, **bad})
        assert [m.marker for m in state["project"].markers] == ["A", "B"]
        assert state.pop("notices")


def test_minimum_height_calls_again(state: State) -> None:
    handle({"type": "minimum", "value": 8_800})
    assert alleles(state, "clean") == [100, 100]
    assert not state["project"].calls_are_outdated


def test_unknown_or_outdated_requests_do_nothing(state: State) -> None:
    before = state["project"].to_json()
    for action in (
        {"type": "explode"},
        {"type": "go", "sample": "gone"},
        {"type": "review", "sample": "gone", "marker": "A", "alleles": []},
        {"type": "undo"},
    ):
        handle(action)
    assert state["project"].to_json() == before


def payload(project: Project, sample: str, marker: str | None = None) -> dict[str, Any]:
    data = viewer_payload(project, sample, marker, [], 0.8)
    json.dumps(data, allow_nan=False)  # the browser must be able to read it
    return data


def test_payload_explains_a_call(state: State) -> None:
    data = payload(state["project"], "stutter", "A")
    call = data["call"]
    assert call["toCheck"] and call["reasons"]
    assert {c["allele"] for c in call["candidates"]} == {98, 100}
    assert [o["id"] for o in data["others"]] == ["clean"]
    assert data["others"][0]["genotype"] == "100/110"


def test_payload_says_when_the_automatic_call_changed(state: State) -> None:
    decide("clean", [100, 110])
    result = results_of(state["project"].samples["clean"])["A"]
    assert result.review is not None
    state["project"].config.min_peak_height = 8_800
    state["project"].call_all()
    data = payload(state["project"], "clean", "A")
    assert review.automatic_alleles(result) != data["call"]["automatic"]
    assert "has changed" in data["call"]["reasons"][0]


def test_payload_survives_odd_traces() -> None:
    sizes = np.array([0, np.nan, 90, 95, 94, 100, np.inf])
    odd = Sample("odd", "odd.fsa", trace=Trace("odd", sizes, {"VIC": np.arange(7.0)}))
    unsized = Trace("u", np.array([]), {"VIC": np.zeros(5)})
    blank = Trace("b", np.array([]), {"VIC": np.array([])})
    project = Project(
        {
            "odd": odd,
            "unsized": Sample("unsized", "u.fsa", trace=unsized),
            "blank": Sample("blank", "b.fsa", trace=blank),
            "none": Sample("none", "n.fsa"),
        }
    )
    trace = payload(project, "odd")["trace"]
    assert trace["x"] == [90, 95, 100]
    assert trace["y"]["VIC"] == [2, 3, 5]
    assert payload(project, "unsized")["trace"]["sized"] is False
    assert payload(project, "blank")["trace"] is None
    assert payload(project, "none")["trace"] is None


def test_sample_list_says_what_to_look_at(state: State) -> None:
    project = state["project"]

    def notes(marker: str | None) -> list[tuple[str, bool]]:
        data = viewer_payload(project, "clean", marker, queue(), 0.8)
        return [(s["note"], s["toCheck"]) for s in data["samples"]]

    assert notes("A") == [("100/110", False), ("100/100", True), ("no call", True)]
    assert notes(None) == [
        ("2 peaks", False),
        ("1 to check", True),
        ("1 to check", True),
    ]


def test_every_part_of_the_viewer_is_loaded_and_every_button_has_a_method() -> None:
    folder = Path(component.__file__).parent
    source = Path(component.__file__).read_text(encoding="utf-8")
    scripts = {
        path.name: path.read_text(encoding="utf-8") for path in folder.glob("*.js")
    }
    assert all(f'"{name}"' in source for name in scripts)
    gallery = scripts.pop("gallery.js") + scripts["shared.js"]
    for code in ("\n".join(scripts.values()), gallery):
        for name in set(re.findall(r'data-do="(\w+)"', code)):
            assert re.search(rf"^  {name}\(", code, re.MULTILINE), name


def test_a_marker_that_is_gone_is_explained(state: State) -> None:
    handle({"type": "review", "sample": "clean", "marker": "A", "alleles": [100, 100]})
    state["project"].markers.clear()
    handle({"type": "list_peaks", "marker": "A"})
    assert "not there any more" in state["notices"][0]

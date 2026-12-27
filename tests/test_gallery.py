"""One marker in every sample: what stands out, and deciding several at once."""

import json
from collections.abc import Iterator
from typing import Any
from unittest.mock import patch

import pytest
from helpers import make_marker, open_page, results_of, traced_sample

from fla_pipeline import review
from fla_pipeline.analysis.standouts import settings_problem, usual_range
from fla_pipeline.models.sample import BLANK
from fla_pipeline.project import Project
from interface import session
from interface.viewer.actions import handle, queue
from interface.viewer.gallery import gallery_payload
from interface.viewer.payload import viewer_payload

State = dict[str, Any]


def plate() -> Project:
    """Twelve alike samples, one far from them, one without peaks, and a blank."""
    samples = {
        f"s{i}": traced_sample(f"s{i}", {120: 9_000, 124: 8_500}) for i in range(12)
    }
    samples["far"] = traced_sample("far", {88: 9_000})
    samples["empty"] = traced_sample("empty", {})
    samples["NTC"] = traced_sample("NTC", {})
    samples["NTC"].kind = BLANK
    project = Project(samples, [make_marker(bins=(82, 128))])
    project.call_all()
    return project


@pytest.fixture
def state() -> Iterator[State]:
    values: State = {"project": plate(), "reviewer": "Ana", "view_gallery": "A"}
    with patch.object(session.st, "session_state", values):
        yield values


def groups(state: State) -> dict[str, list[dict[str, Any]]]:
    data = gallery_payload(state["project"], "A", "s0", 0.8)
    json.dumps(data)
    return {group["title"]: group["samples"] for group in data["groups"]}


def alleles(state: State, name: str) -> list[int]:
    return results_of(state["project"].samples[name])["A"].alleles


def test_usual_alleles() -> None:
    many = [[205, 205]] * 30 + [[196, 214]] * 3
    assert usual_range(many + [[127, 205], [266, 266]], 3) == (196, 214)
    # A second common group is no mistake, and a few samples say nothing.
    assert usual_range(many + [[266, 266]] * 8, 3) == (196, 266)
    assert usual_range(many[:5], 3) is None
    assert usual_range(many + [[266, 266]], 233) == (196, 214)


def test_a_mistyped_marker_is_explained_and_never_shown_below_zero() -> None:
    project = plate()
    marker = project.markers[0]
    marker.bins, marker.repeat_unit = (100, 101), 233
    project.call_all()
    with patch.object(session.st, "session_state", {"project": project}):
        data = gallery_payload(project, "A", "s0", 0.8)
    assert "233 bp" in data["problem"] and "100–101" in data["problem"]
    # From the shortest peaks that are read to the end of the traces.
    assert data["from"] == 50 and 129 < data["to"] < 131
    assert settings_problem(make_marker(bins=(82, 128)), [[120, 124]] * 12) == ""


def test_calls_that_stand_out_come_first(state: State) -> None:
    found = groups(state)
    assert list(found) == ["Stands out", "120/124", "Empty blanks"]
    assert [s["id"] for s in found["Stands out"]] == ["far", "empty"]
    assert found["Stands out"][0]["why"] == "88 is far from the usual alleles, 120–124."
    assert not found["Empty blanks"][0]["open"]
    # The view fits the usual alleles, and every trace has the same sizes.
    data = gallery_payload(state["project"], "A", "s0", 0.8)
    assert data["usual"][0] > 88 and data["usual"][1] > 124
    assert data["markers"] == [{"name": "A", "toCheck": 2}]
    lengths = {len(s["y"]) for group in found.values() for s in group}
    assert len(lengths) == 1
    first = found["120/124"][0]
    tallest = first["y"].index(max(first["y"]))
    assert data["from"] + tallest * data["step"] == pytest.approx(120, abs=0.2)


def test_a_far_allele_is_to_check_on_every_page(state: State) -> None:
    project = state["project"]
    result = results_of(project.samples["far"])["A"]
    assert result.alleles == [88, 88]
    assert review.call_status(result) == review.CHECK
    assert ("far", "A") in queue()
    assert "far" not in {c.sample_id for c in project.analysis_calls() if c.alleles}
    # A person can still say that it is real, also after calling again.
    handle({"type": "decide", "samples": ["far"], "marker": "A"})
    project.call_all()
    result = results_of(project.samples["far"])["A"]
    assert review.call_status(result) == review.ACCEPTED


def test_one_sample_starts_at_the_usual_alleles_and_its_own(state: State) -> None:
    project = state["project"]
    project.markers[0].bins = (60, 200)
    project.call_all()

    def look(name: str) -> list[float]:
        return viewer_payload(project, name, "A", [], 0.8)["call"]["look"]

    assert look("s0") == look("empty") == [112, 132]
    assert look("far") == [80, 132]
    # Not if the marker is hardly wider than that.
    project.markers[0].bins = (112, 130)
    project.call_all()
    assert look("s0") is None


def test_a_group_is_accepted_and_undone_in_one_step(state: State) -> None:
    names = [f"s{i}" for i in range(12)]
    handle({"type": "decide", "samples": names, "marker": "A"})
    assert all(s["reviewed"] and not s["open"] for s in groups(state)["120/124"])
    result = results_of(state["project"].samples["s3"])["A"]
    assert review.call_status(result) == review.ACCEPTED
    assert result.review_history[0]["reviewer"] == "Ana"
    assert session.viewed_gallery() == "A"

    handle({"type": "undo"})
    assert not any(s["reviewed"] for s in groups(state)["120/124"])
    assert session.viewed_gallery() == "A"
    assert not state["review_undo"]


def test_setting_one_genotype_for_several(state: State) -> None:
    decide = {"type": "decide", "samples": ["far", "empty"], "marker": "A"}
    handle({**decide, "alleles": [120, 124]})
    assert alleles(state, "far") == alleles(state, "empty") == [120, 124]
    assert list(groups(state)) == ["120/124", "Empty blanks"]
    handle({**decide, "alleles": []})
    assert list(groups(state)) == ["120/124", "No call", "Empty blanks"]
    handle({**decide, "alleles": [120]})
    assert "2 alleles" in state.pop("notices")[0]
    assert alleles(state, "far") == []
    # A sample that is gone, or accepting nothing, leaves no step to undo.
    steps = len(state["review_undo"])
    handle({**decide, "samples": ["gone"]})
    assert len(state["review_undo"]) == steps


def test_opening_a_trace_leaves_the_gallery(state: State) -> None:
    handle({"type": "go", "sample": "far", "marker": "A"})
    assert session.viewed_gallery() is None
    assert session.viewed() == ("far", "A")
    handle({"type": "gallery", "marker": None})
    assert session.viewed_gallery() == "A"
    state["project"].markers.clear()
    assert session.viewed_gallery() is None


def test_peak_lists_stay_together() -> None:
    project = plate()
    project.read_marker_as(project.markers[0], "peaks")
    project.call_all()
    with patch.object(session.st, "session_state", {"project": project}):
        data = gallery_payload(project, "A", "s0", 0.8)
    assert data["usual"] is None
    assert "Peak lists" in [group["title"] for group in data["groups"]]


def test_the_page_opens() -> None:
    app = open_page("traces", project=plate())
    app.session_state["view_gallery"] = "A"
    app.run()
    assert not app.exception

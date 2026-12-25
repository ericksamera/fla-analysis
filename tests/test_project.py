"""What a project must keep right, whichever page is open."""

import json
from typing import Any
from unittest.mock import patch

import pytest
from helpers import make_marker, open_page, traced_sample

from fla_pipeline import review
from fla_pipeline.config import DistanceConfig, GlobalConfig
from fla_pipeline.project import Project
from interface import session


def called_project() -> Project:
    markers = [make_marker("A", bins=(90, 105)), make_marker("B", bins=(108, 120))]
    project = Project({"s": traced_sample("s", {100: 9_000, 112: 8_000})}, markers)
    project.call_all()
    return project


def reopen(project: Project) -> Project:
    return Project.from_dict(json.loads(project.to_json()))


def test_round_trip_changes_nothing() -> None:
    project = called_project()
    project.samples["s"].metadata["Population"] = "North"
    project.config.min_peak_height = 1500
    project.distance_config = DistanceConfig(
        metric="shared_alleles", min_sample_count=3
    )
    restored = reopen(project)
    assert json.loads(restored.to_json()) == json.loads(project.to_json())
    assert restored.config == project.config
    assert restored.populations == ["North"]


def test_projects_saved_by_earlier_versions_still_open() -> None:
    data = json.loads(called_project().to_json())
    del data["called_with"], data["distance_config"]
    project = Project.from_dict(data)
    assert len(project.calls()) == 2
    assert project.distance_config == DistanceConfig()
    # Their calls were made by older rules.
    assert project.calls_are_outdated


def test_deleted_markers_leave_every_result() -> None:
    project = called_project()
    assert [c.marker for c in project.calls()] == ["A", "B"]
    project.remove_marker(project.markers[1].marker_uid)
    assert [c.marker for c in project.calls()] == ["A"]


def test_outdated_calls_are_noticed_even_after_reopening() -> None:
    project = called_project()
    project.rename_marker(project.markers[0], "Renamed")
    assert not project.calls_are_outdated
    assert not reopen(project).calls_are_outdated

    project.markers[0].bins = (94, 105)
    assert project.calls_are_outdated
    restored = reopen(project)
    assert restored.calls_are_outdated
    app = open_page("traces", project=restored)
    assert any("called with other settings" in w.value for w in app.warning)
    restored.call_all()
    assert not restored.calls_are_outdated

    restored.config.min_peak_height += 1
    assert restored.calls_are_outdated


def test_renaming_keeps_reviews_and_refuses_duplicates() -> None:
    project = called_project()
    results = project.samples["s"].marker_results
    assert results is not None
    review.record_review(results["A"], [])
    with pytest.raises(ValueError, match="already called"):
        project.rename_marker(project.markers[0], "B")
    project.rename_marker(project.markers[0], "C")
    calls = {c.marker: c.result for c in project.calls()}
    assert list(calls) == ["C", "B"]
    assert calls["C"].marker == "C"
    assert calls["C"].review is not None


def test_opening_a_project_replaces_the_old_one_and_its_undo_steps() -> None:
    state: dict[str, Any] = {
        "project": Project(),
        "view_sample": "old",
        "review_undo": ["old"],
        "unsaved_changes": 2,
    }
    saved = called_project()
    with patch.object(session.st, "session_state", state):
        session.load_project(json.loads(saved.to_json()))
    assert len(state["project"].calls()) == 2
    assert set(state) == {"project", "notices"}


def test_malformed_file_leaves_the_open_project_alone() -> None:
    state: dict[str, Any] = {"project": Project(config=GlobalConfig(ploidy=1))}
    original = state.copy()
    broken = {
        "version": "2.1.0",
        "samples": [{"file_path": "missing-sample-id.fsa"}],
        "marker_list": [],
        "global_config": {},
    }
    with patch.object(session.st, "session_state", state):
        with pytest.raises(KeyError):
            session.load_project(broken)
    assert state == original

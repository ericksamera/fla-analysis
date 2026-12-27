"""Recognizing the size standard, and correcting it by hand."""

import json
from typing import Any
from unittest.mock import patch

import numpy as np
import pytest
from helpers import button, make_marker, open_page, results_of

from fla_pipeline import review
from fla_pipeline.core.size_standard import (
    GS500,
    GS600,
    STANDARDS,
    find_sizing,
    make_sizing,
    size_trace,
    standard_named,
    standard_peaks,
)
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project
from interface import session
from interface.viewer.actions import handle, sizing_draft
from interface.viewer.payload import standard_payload, viewer_payload

LIMIT = 32_000


def scan_of(size: Any) -> Any:
    """A run like a real one: fast at first, slowest around 300 bp."""
    size = np.asarray(size, dtype=float)
    return 1_100 + 9.2 * size + 0.0115 * size**2 - 0.0000115 * size**3


def run(
    standard: str = GS600,
    without: tuple[int, ...] = (),
    extra: tuple[tuple[float, int, float], ...] = (),
    alleles: dict[float, int] | None = None,
) -> dict[str, np.ndarray]:
    """Signals by scan. `extra` holds (size, height, width) of junk in the standard."""
    scans = np.arange(int(scan_of(STANDARDS[standard][-1])) + 300)
    noise = np.random.default_rng(1).normal(0, 5, (2, len(scans)))

    def bell(size: float, height: float, width: float = 2.4) -> np.ndarray:
        return height * np.exp(-((scans - scan_of(size)) ** 2) / (2 * width**2))

    liz, vic = noise
    for size in STANDARDS[standard]:
        if size not in without:
            liz = liz + bell(size, 3_000)
    for place, tall, width in extra:
        liz = liz + bell(place, tall, width)
    for place, tall in (alleles or {}).items():
        vic = vic + bell(place, tall)
    liz = liz + bell(3, 90_000, 8)  # leftover primer
    return {"LIZ": np.minimum(liz, LIMIT + 700), "VIC": np.minimum(vic, LIMIT + 700)}


def largest_error(sizes: np.ndarray) -> float:
    truth = np.arange(80, 480, 7)
    return float(
        max(abs(np.interp(scan_of(truth), np.arange(len(sizes)), sizes) - truth))
    )


@pytest.mark.parametrize("standard", [GS600, GS500])
def test_an_unsized_run_is_sized_without_being_told_the_standard(standard: str) -> None:
    sizes, sizing = size_trace(np.zeros(0), run(standard), None, LIMIT)
    assert sizing.standard == standard
    assert len(sizing.scans) == len(STANDARDS[standard])
    assert not sizing.problem
    assert largest_error(sizes) < 0.5


def test_spikes_and_leaking_light_do_not_spoil_the_sizing() -> None:
    # As on a real plate that the instrument failed: a spike, and light from NED.
    channels = run(extra=((204.5, 32_767, 0.8), (224, 1_000, 2)))
    channels["NED"] = run(alleles={224: 60_000})["VIC"]
    _, sizing = size_trace(np.zeros(0), channels, GS600, LIMIT)
    assert not sizing.problem and not sizing.unexplained
    assert largest_error(sizing.sizes_of_scans(8_000)) < 0.5


def test_missing_and_extra_peaks() -> None:
    peaks = standard_peaks(run(without=(140, 300), extra=((230, 2_000, 2.4),)), LIMIT)
    sizing = find_sizing(peaks, GS600)
    assert sizing.missing == [140, 300]
    assert not sizing.misplaced
    # Two are missing while a strong peak has no label: better look at it.
    assert "without a label" in sizing.problem
    assert "not found" in find_sizing({100: 500.0, 300: 500.0}, GS600).problem


def test_sizes_in_the_file_are_kept_unless_they_are_wrong() -> None:
    channels = run()
    good, _ = size_trace(np.zeros(0), channels, GS600, LIMIT)
    kept, sizing = size_trace(good, channels, GS600, LIMIT)
    assert kept is good and not sizing.problem
    fixed, sizing = size_trace(good + 7, channels, GS600, LIMIT)
    assert not sizing.problem
    np.testing.assert_allclose(fixed, good)
    # Without a readable standard, there is nothing better than what the file says.
    silent = {**channels, "LIZ": np.zeros(len(good))}
    kept, sizing = size_trace(good, silent, GS600, LIMIT)
    assert kept is good and sizing.problem


def test_names_of_standards() -> None:
    assert standard_named("GS600LIZ") == GS600
    assert standard_named("GS500(-250)LIZ") == GS500
    assert standard_named("GS500ROX") is None
    assert standard_named("") is None


# --- Correcting it in the app ---


@pytest.fixture
def project() -> Project:
    samples = {}
    for name in ("a", "b"):
        channels = run(alleles={210: 9_000, 216: 8_000})
        smap, sizing = size_trace(np.zeros(0), channels, None, LIMIT)
        trace = Trace(name, smap, channels, sizing=sizing)
        samples[name] = Sample(name, f"{name}.fsa", trace=trace)
    project = Project(samples, [make_marker(bins=(200, 230))])
    project.call_all()
    return project


def test_a_wrong_label_is_noticed_fixed_and_used(project: Project) -> None:
    trace = project.samples["a"].trace
    assert trace is not None and trace.sizing is not None
    right = dict(trace.sizing.scans)
    state: dict[str, Any] = {"project": project}
    with patch.object(session.st, "session_state", state):
        session.show_in_viewer("a", standard=True)
        before = trace.smap.copy()

        handle({"type": "place_label", "size": 200, "scan": right[214]})
        draft = sizing_draft("a")
        assert draft is not None and draft.misplaced == [200]
        assert 214 not in draft.scans  # a peak has only one label
        payload = standard_payload(project, "a", draft)["standard"]
        assert payload["changed"] and "200 bp" in payload["problem"]
        json.dumps(payload, allow_nan=False)
        np.testing.assert_array_equal(trace.smap, before)  # only a draft

        handle({"type": "find_labels", "keep": True})
        draft = sizing_draft("a")
        assert draft is not None and draft.scans == right
        handle({"type": "use_sizing"})
        assert sizing_draft("a") is None
        assert trace.sizing is not None and trace.sizing.by_hand
        assert results_of(project.samples["a"])["A"].alleles == [210, 216]


def test_calls_wait_until_the_sizing_is_checked(project: Project) -> None:
    trace = project.samples["a"].trace
    assert trace is not None and trace.sizing is not None
    scans = dict(trace.sizing.scans)
    scans[400] = scans.pop(380)
    trace.resize(make_sizing(GS600, STANDARDS[GS600], scans, {}))
    project.call_all()
    result = results_of(project.samples["a"])["A"]
    assert review.call_status(result) == review.CHECK
    assert result.qc_flags[0].startswith("Check the sizing.")
    assert review.call_status(results_of(project.samples["b"])["A"]) == review.GOOD

    restored = Project.from_dict(json.loads(project.to_json())).samples["a"].trace
    assert restored is not None and restored.sizing == trace.sizing

    app = open_page("samples", project=project)
    button(app, "Check sizing").click().run()
    assert app.session_state["view_standard"]
    assert not app.exception


def test_an_own_standard_can_be_used_for_every_sample(project: Project) -> None:
    sizes = [s for s in STANDARDS[GS600] if 80 <= s <= 500]
    state: dict[str, Any] = {"project": project}
    with patch.object(session.st, "session_state", state):
        session.show_in_viewer("a", standard=True)
        handle({"type": "find_labels", "name": "Own sizes", "sizes": [50, 60]})
        assert "at least" in state.pop("notices")[0]
        handle({"type": "find_labels", "name": "Own sizes", "sizes": sizes})
        handle({"type": "use_sizing", "all": True})
    for sample in project.samples.values():
        assert sample.trace is not None and sample.trace.sizing is not None
        assert sample.trace.sizing.sizes == sizes
        assert largest_error(sample.trace.smap) < 0.5


def test_projects_saved_without_labels_can_still_be_checked(project: Project) -> None:
    data = json.loads(project.to_json())
    for sample in data["samples"]:
        del sample["fsa_data"]["sizing"]
    old = Project.from_dict(data)
    payload = standard_payload(old, "a", None)
    assert payload["standard"]["name"] == GS600
    assert not payload["standard"]["problem"]
    assert viewer_payload(old, "a", None, [], 0.8)["sample"]["sizing"] == ""


def test_the_wrong_label_is_blamed_and_not_its_neighbors() -> None:
    right = find_sizing(standard_peaks(run(), LIMIT), GS600).scans
    for size, other in ((200, 214), (320, 314), (420, 440), (100, 114)):
        scans = {s: at for s, at in right.items() if s != other} | {size: right[other]}
        sizing = make_sizing(GS600, STANDARDS[GS600], scans, {})
        assert sizing.misplaced == [size]
        assert max(abs(e) for s, e in sizing.errors.items() if s != size) < 0.75

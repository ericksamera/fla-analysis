"""Calling must stay accurate on simulated plates, artifacts included."""

import json
from typing import Any

import numpy as np
import pytest
from helpers import make_marker, results_of, traced_sample
from plates import SIZES, STANDARD, accuracy, bell, plate

from fla_pipeline import review
from fla_pipeline.config import GlobalConfig
from fla_pipeline.core.peak_detector import detect_peaks
from fla_pipeline.core.sizing import settle, shift_onto_bins
from fla_pipeline.models.peak import SPIKE, TOO_NARROW
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

LIZ = np.sum([bell(size, 1_500) for size in STANDARD], axis=0)


@pytest.mark.parametrize(
    "artifacts", [{}, {"spikes": 2}, {"shift": 0.25}, {"spikes": 0.5, "shift": 0.2}]
)
def test_plates_are_called_right(artifacts: dict[str, Any]) -> None:
    scores = [accuracy(*plate(seed, **artifacts)) for seed in range(4)]
    right, silent_errors = np.mean(scores, axis=0)
    assert right > 0.97
    assert silent_errors < 0.01


# --- Spikes ---


def test_a_spike_in_several_dyes_is_removed_without_a_doubt() -> None:
    spike = bell(110, 6_000, sd=0.07)
    channels = {"VIC": bell(100, 9_000) + spike, "NED": spike, "LIZ": LIZ}
    found = detect_peaks(SIZES, channels, GlobalConfig())
    assert [p.position for p in found.peaks["VIC"]] == [pytest.approx(100, abs=0.1)]
    assert [p.reason for p in found.suppressed["VIC"]] == [SPIKE]

    project = Project({"s": traced_sample("s", {})}, [make_marker(bins=(90, 120))])
    sample = project.samples["s"]
    sample.trace = Trace("s", SIZES, channels)
    project.call_all()
    result = results_of(sample)["A"]
    assert result.alleles == [100, 100]
    assert review.call_status(result) == review.GOOD
    # It can still be chosen by hand, and says why it was left out.
    choices = review.candidate_peaks(sample, project.markers[0], project.config)
    assert choices[110].ignored == SPIKE


def test_a_narrow_peak_in_one_dye_is_removed_but_checked() -> None:
    channels = {"VIC": bell(100, 9_000) + bell(110, 6_000, sd=0.07), "LIZ": LIZ}
    sample = traced_sample("s", {})
    sample.trace = Trace("s", SIZES, channels)
    project = Project({"s": sample}, [make_marker(bins=(90, 120))])
    project.call_all()
    result = results_of(sample)["A"]
    assert result.alleles == [100, 100]
    assert review.call_status(result) == review.CHECK
    assert TOO_NARROW in result.qc_flags[0]


def test_an_allele_under_a_spike_is_kept_and_checked() -> None:
    channels = {"VIC": bell(100, 4_000) + bell(100, 9_000, sd=0.05), "LIZ": LIZ}
    found = detect_peaks(SIZES, channels, GlobalConfig())
    (peak,) = found.peaks["VIC"]
    assert "spike on top" in peak.doubt


def test_wide_and_weak_peaks_are_not_spikes() -> None:
    noise = np.random.default_rng(3).normal(0, 25, len(SIZES))
    dna = bell(110, 1_200, sd=0.2) + bell(200, 5_000, sd=0.45) + bell(205, 60_000)
    channels = {"VIC": np.minimum(dna, 32_000) + noise, "LIZ": LIZ}
    found = detect_peaks(SIZES, channels, GlobalConfig())
    assert len(found.peaks["VIC"]) == 3
    assert not found.suppressed


# --- Size shifts ---


def test_markers_must_agree_before_a_sample_is_moved() -> None:
    assert shift_onto_bins([0.3, 0.32, 0.28]) == pytest.approx(-0.3)
    assert shift_onto_bins([0.3, 0.3]) == 0  # too few markers
    assert shift_onto_bins([0.6, 0.0, -0.6]) == 0  # they disagree
    assert shift_onto_bins([0.9, 0.9, 0.9]) == 0  # may be another allele


def test_the_typical_sample_stays_where_it_was_measured() -> None:
    assert settle([0.2, 0.2, 0.2, 0.6], bins_are_fixed=False) == [0, 0, 0, 0.4]
    assert settle([0.2, 0.2, 0.2, 0.6], bins_are_fixed=True) == [0.2, 0.2, 0.2, 0.6]
    assert settle([], bins_are_fixed=False) == []


def test_a_shifted_sample_is_lined_up_once_and_says_so() -> None:
    project, _ = plate(1, samples=12)
    before = {(c.sample_id, c.marker): c.alleles for c in project.calls()}
    sample = project.samples["s3"]
    assert sample.trace is not None and sample.trace.size_shift == 0
    sample.trace = Trace("s3", SIZES + 0.5, sample.trace.channels)

    project.call_all()
    project.call_all()  # must not move it further
    assert {(c.sample_id, c.marker): c.alleles for c in project.calls()} == before
    assert sample.trace.size_shift == pytest.approx(-0.5, abs=0.1)
    assert "moved by" in results_of(sample)["di1"].qc_flags[-1]

    restored = Project.from_dict(json.loads(project.to_json())).samples["s3"].trace
    assert restored is not None
    np.testing.assert_allclose(restored.smap, sample.trace.smap)
    np.testing.assert_allclose(restored.measured_sizes, SIZES + 0.5)


def test_unsized_scans_stay_unsized() -> None:
    trace = Trace("t", np.array([0.0, 0.0, 50.0, 50.1]), {})
    trace.shift_sizes(0.3)
    trace.shift_sizes(0.2)
    np.testing.assert_allclose(trace.smap, [0, 0, 50.2, 50.3])

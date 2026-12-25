"""Calls that could be wrong must reach a person, whatever their peaks look like."""

from typing import Any

import pytest
from helpers import make_marker, open_page, results_of, traced_sample

from fla_pipeline import review
from fla_pipeline.config import GlobalConfig, Ladder
from fla_pipeline.models.peak import RemovedPeak
from fla_pipeline.project import Project

HAPLOID = GlobalConfig(ploidy=1, diploid_strategy="haploid")
FOURS = {
    "repeat_unit": 4,
    "ladder": Ladder(position=100, name=100, step=4, repeat_unit=4, fixed=True),
}


@pytest.mark.parametrize(
    "peaks, settings, config, alleles, reason",
    [
        ({100: 9_000, 102: 8_500}, FOURS, None, [100, 102], "between the bins"),
        ({100: 9_000, 110: 2_500}, {}, None, [100, 100], "weak second allele"),
        ({100: 4_000, 110: 900}, {}, None, [100, 100], "weak second allele"),
        ({100: 1_050}, {}, None, [100, 100], "only allele is weak"),
        ({123: 9_000}, {}, None, [123, 123], "outside the marker's range"),
        ({100: 9_000, 110: 8_900}, {}, HAPLOID, [100], "second peak at 110"),
        # Clear calls must not be sent to review.
        ({100: 9_000}, {}, None, [100, 100], None),
        ({100: 9_000, 98: 2_000}, {}, None, [100, 100], None),
        ({100: 9_000, 110: 7_000}, {}, None, [100, 110], None),
        ({100: 9_000, 98: 4_000}, {}, HAPLOID, [100], None),
        ({101: 9_000, 111: 8_500}, {}, None, [101, 111], None),
    ],
)
def test_reasons(
    peaks: dict[float, int],
    settings: dict[str, Any],
    config: GlobalConfig | None,
    alleles: list[int],
    reason: str | None,
) -> None:
    marker = make_marker(**{"bins": (90, 120), **settings})
    project = Project(
        {"s": traced_sample("s", peaks)}, [marker], config or GlobalConfig()
    )
    project.call_all()
    result = results_of(project.samples["s"])["A"]
    assert result.alleles == alleles
    if reason:
        assert review.call_status(result) == review.CHECK
        assert reason in result.qc_flags[0]
    else:
        assert review.call_status(result) == review.GOOD


def test_a_neighboring_marker_keeps_its_own_peaks() -> None:
    markers = [make_marker("A", bins=(90, 105)), make_marker("B", bins=(107, 120))]
    project = Project({"s": traced_sample("s", {100: 5_000, 107: 9_000})}, markers)
    project.call_all()
    assert [c.alleles for c in project.calls()] == [[100, 100], [107, 107]]


def test_reviewer_can_choose_peaks_that_calling_ignored() -> None:
    sample = traced_sample("s", {100: 9_000, 110: 700})
    project = Project({"s": sample}, [make_marker(bins=(90, 120))])
    project.call_all()
    sample.suppressed_peaks = {"VIC": [RemovedPeak(104.0, 1_200.0)]}
    found = review.candidate_peaks(sample, project.markers[0], project.config)
    assert {size: bool(c.ignored) for size, c in found.items()} == {
        100: False,
        104: True,
        110: True,
    }


def test_same_allele_gets_the_same_name_in_every_sample() -> None:
    samples = {
        name: traced_sample(name, {size: 9_000})
        for name, size in {"a": 100.45, "b": 100.55, "c": 102.5}.items()
    }
    project = Project(samples, [make_marker(bins=(90, 120))])
    project.call_all()
    a, b, c = (call.alleles[0] for call in project.calls())
    assert a == b == c - 2


def test_every_result_uses_the_same_calls() -> None:
    samples = {
        "good": traced_sample("good", {100: 9_000, 110: 8_000}),
        "doubtful": traced_sample("doubtful", {100: 9_000, 98: 6_300}),
    }
    project = Project(samples, [make_marker(bins=(90, 120))])
    project.call_all()
    used = {c.sample_id: c.alleles for c in project.analysis_calls()}
    assert used == {"good": [100, 110], "doubtful": []}
    app = open_page("results", project=project)
    assert "same 1 of 2 calls" in app.caption[0].value

    review.record_review(results_of(samples["doubtful"])["A"], [100, 100])
    assert all(c.alleles for c in project.analysis_calls())


def test_calling_again_reports_changed_genotypes() -> None:
    project = Project(
        {"s": traced_sample("s", {100: 9_000, 110: 1_500})},
        [make_marker(bins=(90, 120))],
    )
    assert project.call_all() == []
    project.config.relative_peak_threshold = 0.1
    (change,) = project.call_all()
    assert (change.before, change.after) == ([100, 100], [100, 110])

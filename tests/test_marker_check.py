"""Warnings about markers, tested on simulated genotypes with a known problem."""

import json

import numpy as np
import pytest
from helpers import make_marker, open_page, project_in, traced_sample

from fla_pipeline import review
from fla_pipeline.analysis.marker_check import (
    DROPOUT,
    HIDDEN,
    MISSING,
    ONE_ALLELE,
    PEAKS,
    STUTTER,
    TOO_FEW,
    TOO_MANY,
    MarkerCheck,
    affects_most,
    check_markers,
    hidden_share,
)
from fla_pipeline.analysis.suspects import suspects
from fla_pipeline.config import DistanceConfig
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.project import Project

SHARES = [0.25, 0.2, 0.2, 0.15, 0.1, 0.1]


def genotypes(
    problem: str = "", count: int = 120, seed: int = 1, level: float = 0.0
) -> list[list[int]]:
    random = np.random.default_rng(seed)
    shares = np.array(SHARES)
    if problem == HIDDEN:
        shares = np.append(shares * (1 - level), level)
    found = []
    for first, second in random.choice(len(shares), (count, 2), p=shares):
        pair = sorted([int(first), int(second)])
        apart = pair[1] - pair[0]
        if problem == HIDDEN:
            pair = [a for a in pair if a < len(SHARES)]
            pair = pair * 2 if len(pair) == 1 else pair
        elif problem == STUTTER and apart == 1 and random.random() < 0.9:
            pair = [pair[1]] * 2
        elif problem == DROPOUT and random.random() < 0.3 * apart:
            pair = [pair[0]] * 2
        elif problem == "inbred" and random.random() < 0.4:
            pair = [pair[0]] * 2
        found.append([100 + 2 * a for a in pair])
    return found


def calls_of(
    found: list[list[int]], marker: str = "A", population: str = "P"
) -> list[Call]:
    return [
        Call(f"{population}{i}", "", population, marker, GenotypeResult(marker, pair))
        for i, pair in enumerate(found)
    ]


def check(calls: list[Call], **marker: object) -> MarkerCheck:
    (result,) = check_markers(calls, [make_marker("A", **marker)], DistanceConfig())
    return result


@pytest.mark.parametrize("seed", range(4))
def test_a_good_marker_has_no_warning(seed: int) -> None:
    result = check(calls_of(genotypes(seed=seed)))
    assert result.signs == () and not result.is_suspect


@pytest.mark.parametrize("problem", [HIDDEN, STUTTER, DROPOUT])
def test_each_problem_is_named(problem: str) -> None:
    result = check(calls_of(genotypes(problem, level=0.25)))
    assert result.signs[0] == problem
    assert result.found is not None and result.expected is not None
    assert result.found < result.expected


@pytest.mark.parametrize("level", [0.0, 0.1, 0.3])
def test_hidden_alleles_are_estimated(level: float) -> None:
    found = [g for g in genotypes(HIDDEN, count=4_000, level=level) if g]
    assert hidden_share(found) == pytest.approx(level, abs=0.02)


def test_populations_that_differ_are_not_mistaken_for_a_problem() -> None:
    # Together there would be no heterozygotes between the two halves.
    north = [[100 + 2 * (a % 3), 100 + 2 * (b % 3)] for a, b in _pairs(60)]
    river = [[110 + 2 * (a % 3), 110 + 2 * (b % 3)] for a, b in _pairs(60)]
    apart = calls_of(north, population="N") + calls_of(river, population="R")
    together = calls_of(north + river)

    assert not check(apart).is_suspect
    assert check(together).is_suspect


def _pairs(count: int) -> list[tuple[int, int]]:
    drawn = np.random.default_rng(3).integers(0, 3, (count, 2))
    return [(int(min(p)), int(max(p))) for p in drawn]


def test_other_signs() -> None:
    assert check(calls_of([[100, 102]] * 40)).signs == (TOO_MANY,)
    assert check(calls_of([[100, 100]] * 40)).signs == (ONE_ALLELE,)
    assert check(calls_of(genotypes(count=10))).signs == (TOO_FEW,)
    assert not check(calls_of(genotypes(count=10))).is_suspect
    half = calls_of([*genotypes(count=60), *[[]] * 40])
    assert check(half).signs == (MISSING,)
    assert check(half).missing == pytest.approx(0.4)
    assert check(half, read_as="peaks").signs == (PEAKS,)


def test_doubtful_calls_are_neither_used_nor_missing() -> None:
    calls = calls_of(genotypes(count=60))
    for call in calls[:20]:
        call.result.confidence = 0.5
    result = check(calls)
    assert result.genotypes == 40 and result.missing == 0


def test_inbreeding_shows_in_most_markers() -> None:
    names = [f"M{i}" for i in range(5)]

    def checks(problem: str) -> list[MarkerCheck]:
        calls = [
            call
            for i, name in enumerate(names)
            for call in calls_of(genotypes(problem if i else "inbred", seed=i), name)
        ]
        return check_markers(calls, [make_marker(n) for n in names], DistanceConfig())

    assert affects_most(checks("inbred"))
    assert not affects_most(checks(""))


# --- The calls behind a warning ---


def plate() -> Project:
    peaks = {
        "clean": {104: 9_000},
        "stutter": {104: 9_000, 102: 4_500},
        "dropout": {104: 9_000, 114: 700},
        "weak": {106: 3_000},
        "none": {},
    }
    samples = {name: traced_sample(name, found) for name, found in peaks.items()}
    project = Project(samples, [make_marker()])
    project.call_all()
    for name, sample in samples.items():
        if name != "none" and sample.marker_results:
            allele = 106 if name == "weak" else 104
            sample.marker_results["A"].alleles = [allele] * 2
    return project


@pytest.mark.parametrize(
    ("sign", "expected", "why"),
    [
        (STUTTER, ["stutter"], "102 is 50% as tall: could be 102/104"),
        (DROPOUT, ["dropout"], "Small peak at 114, 8% as tall: could be 104/114"),
        (HIDDEN, ["none", "weak"], "No peaks"),
        (MISSING, ["none"], "No peaks"),
        (TOO_FEW, [], ""),
    ],
)
def test_suspect_calls(sign: str, expected: list[str], why: str) -> None:
    project = plate()
    found = suspects(project, project.markers[0], sign)

    assert [s.sample_id for s in found] == expected
    if found:
        assert why in found[0].why


def test_reviewed_calls_are_not_suspect() -> None:
    project = plate()
    results = project.samples["stutter"].marker_results
    assert results is not None
    review.record_review(results["A"], [104, 104])
    assert suspects(project, project.markers[0], STUTTER) == []


# --- In the app ---


def suspect_project() -> Project:
    project = Project(markers=[make_marker("Good"), make_marker("Bad")])
    good, bad = genotypes(count=60), genotypes(HIDDEN, count=60, level=0.35)
    for i, (one, other) in enumerate(zip(good, bad)):
        sample = traced_sample(f"s{i}", {})
        sample.marker_results = {
            "Good": GenotypeResult("Good", one),
            "Bad": (
                GenotypeResult("Bad", other)
                if other
                else GenotypeResult.no_call("Bad", "", "No peaks to call.")
            ),
        }
        project.samples[sample.sample_id] = sample
    return project


def test_a_marker_can_be_left_out_of_results() -> None:
    app = open_page("results", project=suspect_project())
    text = " ".join(m.value for m in app.markdown)
    assert "**To check:** Bad." in text

    next(b for b in app.button if b.label == "Marker check").click().run()
    assert not app.exception
    (table,) = [t.value for t in app.dataframe if "Verdict" in t.value]
    assert table["Verdict"].tolist() == ["Keep", "Check"]
    next(b for b in app.button if b.label == "Leave out of results").click().run()
    assert not app.exception

    project = project_in(app)
    assert {c.marker for c in project.analysis_calls()} == {"Good"}
    assert not project.calls_are_outdated or project.called_with is None
    restored = Project.from_dict(json.loads(project.to_json()))
    assert [m.in_results for m in restored.markers] == [True, False]
    app = open_page("results", project=project)
    assert "**Left out:** Bad." in " ".join(m.value for m in app.markdown)


def test_leaving_a_marker_out_does_not_ask_to_call_again() -> None:
    project = plate()
    project.markers[0].in_results = False
    assert not project.calls_are_outdated


def test_every_marker_can_be_left_out() -> None:
    project = suspect_project()
    for marker in project.markers:
        marker.in_results = False
    app = open_page("results", project=project)
    assert "Left out" in " ".join(m.value for m in app.markdown)

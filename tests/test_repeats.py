"""Repeats, controls and blanks."""

import json

import pytest
from helpers import make_marker, open_page, project_in, results_of, traced_sample

from fla_pipeline import review
from fla_pipeline.export.tables import review_table
from fla_pipeline.models.sample import BLANK, CONTROL, SAMPLE, Sample
from fla_pipeline.project import Project
from fla_pipeline.repeats import (
    Role,
    agreement,
    compare_controls,
    compare_repeats,
    settle_repeats,
    suggest_roles,
)


def plate(**peaks: dict[int, int]) -> Project:
    samples = {name: traced_sample(name, found) for name, found in peaks.items()}
    return Project(samples, [make_marker()])


def repeated(second: dict[int, int]) -> Project:
    """Sample `a`, and `b` which is the same one again."""
    project = plate(a={104: 9_000, 110: 8_000}, b=second, c={106: 9_000})
    project.samples["b"].repeat_of = "a"
    project.call_all()
    return project


# --- Roles ---


@pytest.mark.parametrize(
    ("names", "expected"),
    [
        (["NTC_A1", "Blank2", "neg-ctrl"], {n: BLANK for n in range(3)}),
        (["H2O", "PosControl", "ctrl_3"], {0: BLANK, 2: CONTROL}),
        (["W-03", "W-03b", "Watermelon", "Post-1"], {}),
    ],
)
def test_names_suggest_blanks_and_controls(
    names: list[str], expected: dict[int, str]
) -> None:
    samples = {name: Sample(name, "") for name in names}

    found = suggest_roles(samples)
    assert found == {
        names[i]: Role(kind, "", "", names[i]) for i, kind in expected.items()
    }


def test_names_suggest_repeats() -> None:
    samples = {
        name: Sample(name, "", metadata={"Sample Name": label})
        for name, label in {
            "x1": "W1-rep2",
            "x2": "W1",
            "x3": "w1",
            "x4": "W2 dup",
            "x5": "W3",
        }.items()
    }

    assert suggest_roles(samples) == {
        "x1": Role(SAMPLE, "x2", "", "W1-rep2"),
        "x3": Role(SAMPLE, "x2", "", "w1"),
    }
    samples["x1"].repeat_of = samples["x3"].repeat_of = "x2"
    assert suggest_roles(samples) == {}


def test_repeats_of_repeats_point_at_the_first_run() -> None:
    samples = {name: Sample(name, "") for name in "abcd"}
    samples["c"].repeat_of, samples["b"].repeat_of = "b", "a"
    samples["d"].repeat_of = "gone"
    settle_repeats(samples)
    assert [s.repeat_of for s in samples.values()] == ["", "a", "a", ""]

    samples["a"].repeat_of = "c"  # a circle
    settle_repeats(samples)
    assert sum(not s.repeat_of for s in samples.values()) == 2


def test_only_ordinary_samples_count_in_results_and_exports() -> None:
    project = plate(
        a={104: 9_000}, b={104: 9_000}, c={106: 9_000}, d={}, e={104: 9_000}
    )
    project.samples["b"].repeat_of = "a"
    project.samples["c"].kind = CONTROL
    project.samples["d"].kind = BLANK
    project.call_all()

    assert [c.sample_id for c in project.analysis_calls()] == ["a", "e"]
    roles = review_table(project.calls())["Role"].tolist()
    assert roles == ["", "Repeat of a", "Control", "Blank", ""]
    # Without its original, a repeat is the only run there is.
    del project.samples["a"]
    assert [c.sample_id for c in project.analysis_calls()] == ["b", "e"]


def test_roles_are_saved() -> None:
    project = repeated({104: 9_000, 110: 8_000})
    project.samples["c"].kind = CONTROL
    project.samples["c"].expected = {"A": [106, 106]}
    project.rename_marker(project.markers[0], "B")

    loaded = Project.from_dict(json.loads(project.to_json()))
    assert loaded.samples["b"].repeat_of == "a"
    assert loaded.samples["c"].kind == CONTROL
    assert loaded.samples["c"].expected == {"B": [106, 106]}


# --- Blanks ---


def test_an_empty_blank_is_fine_and_one_with_peaks_is_not() -> None:
    project = plate(empty={}, dirty={104: 9_000})
    for sample in project.samples.values():
        sample.kind = BLANK
    project.call_all()

    empty, dirty = (results_of(s)["A"] for s in project.samples.values())
    assert review.call_status(empty) == review.EMPTY
    assert not review.needs_review(empty)
    assert review.needs_review(dirty)
    assert "blank" in dirty.qc_flags[0]


# --- Repeats ---


def test_repeats_that_agree_change_nothing() -> None:
    project = repeated({104: 9_000, 110: 8_000})
    (comparison,) = compare_repeats(project.samples, ["A"])

    assert comparison.compared == ["A"] and not comparison.differences
    assert agreement(project.samples)[:2] == (0, 2)
    assert not any(review.needs_review(c.result) for c in project.calls())


def test_repeats_that_disagree_go_to_review_and_are_counted() -> None:
    project = repeated({104: 9_000, 112: 8_000})
    first, second = (results_of(project.samples[s])["A"] for s in "ab")

    assert first.qc_flags[0].startswith("b is the same sample, but was called")
    assert review.needs_review(first) and review.needs_review(second)
    (comparison,) = compare_repeats(project.samples, ["A"])
    assert len(comparison.differences) == 1
    assert agreement(project.samples)[:2] == (1, 2)

    # Correcting one settles the difference, but not how often calls go wrong.
    review.record_review(second, first.alleles)
    (comparison,) = compare_repeats(project.samples, ["A"])
    assert not comparison.differences
    assert agreement(project.samples)[:2] == (1, 2)
    # Calling again keeps the review, and still knows.
    project.call_all()
    second = results_of(project.samples["b"])["A"]
    assert review.call_status(second) == review.EDITED
    assert agreement(project.samples)[:2] == (1, 2)


def test_failed_repeat_is_not_a_difference() -> None:
    project = repeated({})
    (comparison,) = compare_repeats(project.samples, ["A"])

    assert comparison.skipped == ["A"] and not comparison.differences
    assert agreement(project.samples).compared == 0


def test_interval_of_the_difference() -> None:
    # 1 of 32 alleles: the exact interval is 0.08% to 16.2%.
    from scipy.stats import binomtest

    project = plate()
    project.samples = {}
    for number in range(16):
        project.samples[f"a{number}"] = traced_sample("", {104: 9_000, 110: 8_000})
        size = 112 if number == 0 else 110
        copy = traced_sample("", {104: 9_000, size: 8_000})
        copy.repeat_of = f"a{number}"
        project.samples[f"b{number}"] = copy
    project.call_all()

    found = agreement(project.samples)
    exact = binomtest(1, 32).proportion_ci(method="exact")
    assert found[:2] == (1, 32)
    assert found[2:] == pytest.approx((exact.low, exact.high))


# --- Controls ---


def test_controls_are_compared_with_what_is_expected() -> None:
    project = plate(ctrl={104: 9_000, 110: 8_000})
    project.markers.append(make_marker("B", bins=(121, 128)))
    control = project.samples["ctrl"]
    control.kind = CONTROL
    project.call_all()
    (called,) = [c.alleles for c in project.calls() if c.marker == "A"]

    control.expected = {"A": called, "B": [122, 122]}
    (comparison,) = compare_controls(project.samples, ["A", "B"])
    assert not comparison.differences and comparison.skipped == ["B"]

    control.expected = {"A": [a - 1 for a in called]}
    (comparison,) = compare_controls(project.samples, ["A", "B"])
    assert comparison.differences[0].moved == 1
    assert comparison.moved is None  # one marker alone proves nothing


# --- Screens ---


def test_samples_page_shows_repeats_controls_and_blanks() -> None:
    project = plate(
        a={104: 9_000, 110: 8_000}, b={104: 9_000, 112: 8_000}, c={106: 9_000}, d={}
    )
    project.samples["b"].repeat_of = "a"
    project.samples["c"].kind = CONTROL
    project.samples["d"].kind = BLANK
    project.call_all()
    app = open_page("samples", project=project)

    tables = [frame.value for frame in app.dataframe]
    text = " ".join(m.value for m in app.markdown)
    assert "1 of 2 alleles differ, 50%" in text
    results = [r for t in tables if "Result" in t for r in t["Result"]]
    assert results == ["1 difference", "No genotypes set", "Empty"]


def test_suggestions_change_nothing_until_saved() -> None:
    project = plate(NTC={}, a={104: 9_000})
    project.call_all()
    app = open_page("samples", project=project)
    assert "These look like 1 blank" in " ".join(m.value for m in app.markdown)

    next(b for b in app.button if b.label == "Look at them").click().run()
    assert not app.exception
    assert project_in(app).samples["NTC"].kind == SAMPLE
    next(b for b in app.button if b.key == "save_samples").click().run()
    assert not app.exception
    assert project_in(app).samples["NTC"].kind == BLANK

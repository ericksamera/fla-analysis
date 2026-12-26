"""Learning a marker's stutter, and suggesting its range and repeat."""

from collections.abc import Mapping

import numpy as np
import pytest
from helpers import make_marker, open_page, project_in, results_of, traced_sample
from plates import LOCI, plate

from fla_pipeline import review
from fla_pipeline.analysis.suggest import suggest_settings
from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.stutter import Shares, learn_stutter
from fla_pipeline.project import Project


def project_with(
    odd: Mapping[int, int], stutter: float = 0.1, clear: int = 12
) -> Project:
    """Homozygotes at 100 with some stutter at 98, and one sample "odd"."""
    samples = {
        f"s{i}": traced_sample(f"s{i}", {100: 9_000, 98: int(9_000 * stutter)})
        for i in range(clear)
    }
    samples["odd"] = traced_sample("odd", odd)
    project = Project(samples, [make_marker(bins=(90, 120))])
    project.call_all()
    return project


def odd_call(project: Project) -> tuple[list[int], str]:
    result = results_of(project.samples["odd"])["A"]
    return result.alleles, review.call_status(result)


def test_stutter_is_learned_from_the_samples() -> None:
    project, _ = plate(3)
    for marker in project.markers:
        assert marker.active_stutter is not None
        learned = marker.active_stutter.shorter
        assert learned.typical == pytest.approx(LOCI[marker.marker].stutter, rel=0.15)
        assert learned.most < 2 * learned.typical


def test_common_alleles_one_repeat_away_are_not_learned_as_stutter() -> None:
    random = np.random.default_rng(1)
    alleles = [0.7, 0.8, 0.9] * 8
    shares = [Shares([s], [s]) for s in [*random.normal(0.1, 0.01, 16), *alleles]]
    learned = learn_stutter(shares, make_marker())
    assert learned is not None
    assert learned.shorter.typical == pytest.approx(0.1, abs=0.01)
    assert learned.longer.most < 0.2
    # All samples alike, with two alleles: nothing says what stutter looks like.
    assert learn_stutter([Shares([0.8], [0.0])] * 20, make_marker()) is None


@pytest.mark.parametrize(
    "stutter, beside, expected",
    [
        (0.1, 1_000, ([100, 100], review.GOOD)),
        (0.1, 2_300, ([100, 100], review.CHECK)),  # more than usual
        (0.1, 3_300, ([98, 100], review.CHECK)),
        (0.1, 6_000, ([98, 100], review.GOOD)),
        (0.4, 4_400, ([100, 100], review.GOOD)),  # usual for this marker
    ],
)
def test_a_peak_is_judged_by_the_usual_stutter(
    stutter: float, beside: int, expected: tuple[list[int], str]
) -> None:
    project = project_with({100: 9_000, 98: beside}, stutter)
    assert odd_call(project) == expected
    result = results_of(project.samples["odd"])["A"]
    if expected[1] == review.CHECK:
        assert "usually 10%" in result.qc_flags[0]


def test_few_samples_or_a_limit_set_by_hand_use_the_general_rule() -> None:
    assert project_with({100: 9_000}, clear=4).markers[0].stutter is None
    project = project_with({100: 9_000, 98: 6_000})
    learned = project.markers[0].stutter
    project.markers[0].overrides = {"stutter_ratio_threshold": 0.85}
    project.call_all()
    assert odd_call(project)[0] == [100, 100]
    # What was learned stays with the marker when it is used for a small plate.
    marker = MarkerConfig.model_validate(make_marker().model_dump())
    marker.stutter = learned
    small = Project({"s": traced_sample("s", {100: 9_000})}, [marker])
    small.call_all()
    assert small.markers[0].stutter == learned
    small.markers[0].repeat_unit = 4
    assert small.markers[0].active_stutter is None


def test_range_and_repeat_are_found_from_a_mistyped_marker() -> None:
    project, _ = plate(5)
    for marker in project.markers:
        locus = LOCI[marker.marker]
        good = suggest_settings(project, marker)
        assert good and good.repeat == locus.repeat and good.fits(marker)
        marker.bins, marker.repeat_unit = (locus.low + 6, locus.low + 7), 233
        found = suggest_settings(project, marker)
        assert found and found.repeat == locus.repeat and not found.fits(marker)
        assert locus.low - 15 < found.low < found.high < locus.high + 15
        marker.bins, marker.repeat_unit = (locus.low, locus.high), locus.repeat


def test_a_suggestion_can_be_used() -> None:
    project = project_with({100: 9_000, 108: 9_000})
    marker = project.markers[0]
    marker.bins, marker.repeat_unit = (96, 97), 233
    project.call_all()
    app = open_page("markers", project=project)
    assert "Suggested" in " ".join(m.value for m in app.markdown)
    next(b for b in app.button if b.label == "Use these").click().run()
    assert not app.exception
    changed = project_in(app).markers[0]
    assert changed.repeat_unit == 2
    assert changed.bins[0] <= 98 and changed.bins[1] >= 108
    assert not app.warning
    assert odd_call(project_in(app)) == ([100, 108], review.GOOD)


def test_alleles_just_outside_are_offered_a_wider_range() -> None:
    project = project_with({100: 9_000, 106: 9_000})
    project.markers[0].bins = (96, 104)
    project.call_all()
    app = open_page("markers", project=project)

    def offers() -> bool:
        return "1 has one outside 96\u2013104" in " ".join(
            m.value for m in app.markdown
        )

    def press(label: str) -> None:
        next(b for b in app.button if b.label == label).click().run()

    assert offers()
    press("Keep mine")
    assert not offers() and project_in(app).markers[0].bins == (96, 104)
    # It can still be asked for.
    press("Suggest from peaks")
    assert offers()
    press("Use these")
    assert project_in(app).markers[0].bins == (96, 110)
    assert odd_call(project_in(app)) == ([100, 106], review.GOOD)


def test_too_few_samples_give_no_suggestion() -> None:
    project = project_with({100: 9_000}, clear=2)
    assert suggest_settings(project, project.markers[0]) is None

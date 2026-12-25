"""Two peaks 1 bp apart, which are usually one allele with and without an extra base."""

import numpy as np
import pytest
from helpers import make_marker, open_page, project_in, traced_sample

from fla_pipeline import review
from fla_pipeline.analysis.alleles import split_samples
from fla_pipeline.project import Project

FULL = 104.0


def split_plate(split: str, shares: list[float], repeat: int = 4) -> Project:
    """Homozygotes, each with this share of its allele 1 bp short."""
    samples = {}
    for number, share in enumerate(shares):
        size = FULL + 4 * (number % 3)
        peaks = {size: 9_000 * (1 - share), size - 1: 9_000 * share}
        samples[f"s{number}"] = traced_sample(f"s{number}", peaks)  # type: ignore[arg-type]
    marker = make_marker(repeat_unit=repeat, bins=(100, 116), split_peaks=split)
    project = Project(samples, [marker])
    project.call_all()
    return project


def names(project: Project) -> list[int]:
    return [call.alleles[0] for call in project.calls()]


def test_longer_peak_names_the_allele_whichever_is_taller() -> None:
    project = split_plate("longer", [0.2, 0.4, 0.8, 0.8, 0.6, 0.3])

    assert names(project) == [104, 108, 112] * 2
    assert all(len(set(c.alleles)) == 1 for c in project.calls())
    assert not any(review.needs_review(c.result) for c in project.calls())


def test_checking_each_time_sends_them_to_review() -> None:
    project = split_plate("check", [0.4, 0.4, 0.6, 0.6])

    assert all(review.needs_review(c.result) for c in project.calls())


def test_short_peak_alone_is_named_alike_but_checked() -> None:
    project = split_plate("longer", [0.3, 0.3, 0.3, 0.3, 1.0, 0.3])

    assert names(project) == [104, 108, 112] * 2
    doubtful = [c.sample_id for c in project.calls() if review.needs_review(c.result)]
    assert doubtful == ["s4"]


def test_separate_alleles() -> None:
    call, *_ = split_plate("separate", [0.45, 0.0, 0.0, 0.0]).calls()

    assert call.alleles == [103, 104]
    assert not any("beside" in flag for flag in call.result.qc_flags)


@pytest.mark.parametrize("repeat", [2, 3, 4])
def test_marker_without_split_peaks_is_read_the_same_either_way(repeat: int) -> None:
    random = np.random.default_rng(0)
    steps = random.integers(0, 4, (12, 2))
    plates = []
    for split in ("check", "longer"):
        samples = {
            f"s{i}": traced_sample(
                f"s{i}", {102 + a * repeat: 9_000, 102.01 + b * repeat: 8_000}
            )
            for i, (a, b) in enumerate(steps)
        }
        marker = make_marker(repeat_unit=repeat, bins=(100, 120), split_peaks=split)
        project = Project(samples, [marker])
        project.call_all()
        plates.append([c.alleles for c in project.calls()])
    assert plates[0] == plates[1]


def test_choice_is_offered_only_where_it_matters() -> None:
    def offers(project: Project) -> bool:
        app = open_page("markers", project=project)
        return any(r.label == "Peaks 1 bp apart" for r in app.radio)

    assert not offers(split_plate("check", [0.0, 0.0]))
    project = split_plate("check", [0.4, 0.4, 0.6])
    assert split_samples(project, project.markers[0]) == 3
    assert offers(project)


def test_choosing_calls_every_sample_again() -> None:
    app = open_page("markers", project=split_plate("check", [0.4, 0.4, 0.6]))
    radio = next(r for r in app.radio if r.label == "Peaks 1 bp apart")
    radio.set_value("longer").run()

    assert not app.exception
    project = project_in(app)
    assert project.markers[0].split_peaks == "longer"
    assert not any(review.needs_review(c.result) for c in project.calls())

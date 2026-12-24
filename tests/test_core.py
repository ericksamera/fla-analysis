from typing import Any

import numpy as np
import pytest
from numpy.typing import NDArray

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import Ladder, MarkerConfig
from fla_pipeline.core.ladder import learn_ladder
from fla_pipeline.core.peak_binner import bin_peaks
from fla_pipeline.core.peak_detector import detect_peaks
from fla_pipeline.core.saturation import clipped_runs, estimate_peak
from fla_pipeline.models.peak import Peak

SIZES = np.arange(80, 130, 0.1)


def bell(size: float, height: float, width: float = 0.3) -> NDArray[np.float64]:
    return height * np.exp(-((SIZES - size) ** 2) / (2 * width**2))


def test_detect_peaks_empty_input_has_complete_result() -> None:
    found = detect_peaks(np.array([], dtype=float), {}, GlobalConfig())
    assert (found.peaks, found.suppressed, found.max_liz_intensity) == ({}, {}, 0.0)


@pytest.mark.parametrize("dominant_first", [False, True])
@pytest.mark.parametrize(
    "share, kept, doubted",
    [(0.05, False, False), (0.2, True, True), (0.9, True, False)],
)
def test_pullup_is_a_small_copy_of_a_taller_peak(
    dominant_first: bool, share: float, kept: bool, doubted: bool
) -> None:
    tall = np.minimum(bell(100, 40_000), 32_000)
    channels = {"6-FAM": bell(100, share * 40_000), "VIC": tall}
    if dominant_first:
        channels = dict(reversed(list(channels.items())))

    found = detect_peaks(SIZES, channels, GlobalConfig())

    assert len(found.peaks["VIC"]) == 1
    assert bool(found.peaks["6-FAM"]) is kept
    assert bool(found.suppressed.get("6-FAM")) is not kept
    if kept:
        assert bool(found.peaks["6-FAM"][0].doubt) is doubted


def test_binning_preserves_peak_metadata() -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    peak = Peak(
        position=100.25,
        intensity=40_000.0,
        saturated=True,
        corrected_intensity=40_000.0,
        width=0.7,
    )

    binned = bin_peaks([peak], marker, GlobalConfig()).kept

    assert len(binned) == 1
    assert type(binned[0].position) is float
    assert binned[0].position == 100.0
    assert binned[0].saturated
    assert binned[0].corrected_intensity == 40_000.0
    assert binned[0].width == 0.7
    assert peak.position == 100.25


@pytest.mark.parametrize("height", [35_000, 60_000, 100_000])
def test_saturated_height_is_estimated_from_the_sides(height: float) -> None:
    noise = np.random.default_rng(1).normal(0, 30, len(SIZES))
    signal = np.minimum(bell(100, height) + noise, 32_000)

    (peak,) = detect_peaks(SIZES, {"VIC": signal}, GlobalConfig()).peaks["VIC"]

    assert peak.saturated and not peak.doubt
    assert peak.intensity == pytest.approx(height, rel=0.1)
    assert peak.position == pytest.approx(100, abs=0.05)


def test_ragged_or_cut_off_plateaus_are_one_doubtful_peak() -> None:
    signal = np.array([0, 0, 31_000, 30_500, 29_900, 31_500, 30_100], dtype=float)
    (run,) = clipped_runs(signal, 30_000)
    assert run == (2, 6)
    top = estimate_peak(np.arange(7, dtype=float), signal, run, 30_000)
    assert (top.position, top.height, top.reliable) == (4.0, 31_500.0, False)


# --- Bins ---


def di_marker(**settings: Any) -> MarkerConfig:
    values: dict[str, Any] = {"channel": "VIC", "repeat_unit": 2, "bins": (90, 130)}
    return MarkerConfig(marker="M", **{**values, **settings})


def test_ladder_learns_start_and_spacing_and_ignores_strays() -> None:
    random = np.random.default_rng(2)
    bins = random.integers(0, 20, 80)
    sizes = 91.3 + 1.95 * bins + random.normal(0, 0.08, 80)
    sizes[:8] += 1  # alleles between the bins

    ladder = learn_ladder(list(sizes), di_marker())

    assert ladder is not None
    assert ladder.step == pytest.approx(1.95, abs=0.01)
    names = {ladder.bin_of(91.3 + 1.95 * k)[0] for k in range(20)}
    assert sorted(names) == list(range(min(names), min(names) + 40, 2))


def test_relearning_keeps_allele_names() -> None:
    first = learn_ladder([100.45, 104.45], di_marker())
    assert first is not None and first.bin_of(100.4)[0] == 100
    second = learn_ladder([100.55, 104.55], di_marker(ladder=first))
    assert second is not None and second.bin_of(100.55)[0] == 100


def test_fixed_ladder_is_kept_and_other_repeats_are_not() -> None:
    fixed = Ladder(position=99.2, name=150, step=2.0, repeat_unit=2, fixed=True)
    assert learn_ladder([100.0], di_marker(ladder=fixed)) == fixed
    relearned = learn_ladder([100.0], di_marker(ladder=fixed, repeat_unit=4))
    assert relearned is not None and relearned.bin_of(100)[0] == 100


def test_neighboring_peaks_are_separate_alleles_unless_one_bp_apart() -> None:
    marker = di_marker(
        repeat_unit=4, ladder=Ladder(position=100, name=100, step=4, repeat_unit=4)
    )
    apart = bin_peaks([Peak(100, 9_000), Peak(102.1, 8_000)], marker, GlobalConfig())
    assert [(p.position, bool(p.doubt)) for p in apart.kept] == [
        (100, False),
        (102, True),
    ]
    split = bin_peaks([Peak(100, 9_000), Peak(101, 8_000)], marker, GlobalConfig())
    assert [p.position for p in split.kept] == [100]
    assert "right beside it" in split.kept[0].doubt

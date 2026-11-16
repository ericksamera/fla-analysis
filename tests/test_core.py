import numpy as np
from numpy.typing import NDArray
import pytest

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.core.peak_binner import bin_peaks
from fla_pipeline.core.peak_detector import detect_peaks
from fla_pipeline.models.peak import Peak
from fla_pipeline.utils.saturation import correct_if_saturated


def test_detect_peaks_empty_input_has_complete_result() -> None:
    assert detect_peaks(np.array([], dtype=float), {}, GlobalConfig()) == ({}, 0.0, {})


@pytest.mark.parametrize("dominant_first", [False, True])
def test_pullup_suppression_preserves_dominant_channel(
    monkeypatch: pytest.MonkeyPatch, dominant_first: bool
) -> None:
    smap = np.arange(21, dtype=float)
    weak = np.zeros(21, dtype=float)
    dominant = np.zeros(21, dtype=float)
    weak[10] = 8_000
    dominant[10] = 40_000
    channels = {"6-FAM": weak, "VIC": dominant}
    if dominant_first:
        channels = dict(reversed(list(channels.items())))

    def correct_peak(
        idx: int, sizes: NDArray[np.float64], signal: NDArray[np.float64]
    ) -> tuple[float, float, float]:
        return float(signal[idx]), float(sizes[idx]), 0.5

    monkeypatch.setattr(
        "fla_pipeline.core.peak_detector.correct_if_saturated", correct_peak
    )
    peaks, max_liz, suppressed = detect_peaks(smap, channels, GlobalConfig())

    assert [peak.intensity for peak in peaks["VIC"]] == [40_000.0]
    assert peaks["6-FAM"] == []
    assert suppressed == {"6-FAM": [(10.0, 8_000.0)]}
    assert max_liz == 0.0


def test_binning_preserves_peak_metadata() -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    peak = Peak(
        position=100.25,
        intensity=40_000.0,
        saturated=True,
        corrected_intensity=40_000.0,
        width=0.7,
    )

    binned, _ = bin_peaks([peak], marker, GlobalConfig())

    assert len(binned) == 1
    assert type(binned[0].position) is float
    assert binned[0].position == 100.0
    assert binned[0].saturated
    assert binned[0].corrected_intensity == 40_000.0
    assert binned[0].width == 0.7
    assert peak.position == 100.25


def test_saturation_plateau_at_trace_end_is_bounded(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    def fitted_peak(
        sizes: NDArray[np.float64], signal: NDArray[np.float64]
    ) -> tuple[float, float, float]:
        return 130.0, 4.0, -0.5

    monkeypatch.setattr("fla_pipeline.utils.saturation.fit_gaussian_peak", fitted_peak)
    result = correct_if_saturated(
        3,
        np.arange(5, dtype=float),
        np.array([0, 0, 10, 100, 100], dtype=float),
    )

    assert result == pytest.approx((120.0, 4.0, 1.1775))
    assert all(type(value) is float for value in result)

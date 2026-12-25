from collections import defaultdict
from dataclasses import dataclass, field, replace

import numpy as np
from numpy.typing import NDArray
from scipy.signal import find_peaks

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.core.saturation import clipped_runs, estimate_peak
from fla_pipeline.core.spikes import remove_spikes, width_at_half_height
from fla_pipeline.models.peak import Peak, RemovedPeak

LIZ_MIN_PEAK_HEIGHT = 100
SMALL_PEAK = 0.15  # of the minimum height; lower ones are treated as noise
SMALLEST_PEAK = 100.0

# Pull-up is one dye leaking into another: a small copy at the same position.
PULLUP_DISTANCE = 0.25  # bp
PULLUP_RATIO = 0.10  # up to this share of the taller peak, it is removed
PULLUP_RATIO_SATURATED = 0.30  # past the detector's limit more leaks: check these

SuppressedPeaks = dict[str, list[RemovedPeak]]


@dataclass
class DetectedPeaks:
    peaks: dict[str, list[Peak]] = field(default_factory=dict)
    # Under the minimum height: never called, but may show that an allele was missed.
    small: dict[str, list[Peak]] = field(default_factory=dict)
    suppressed: SuppressedPeaks = field(default_factory=dict)
    max_liz_intensity: float = 0.0

    def moved(self, shift: float) -> "DetectedPeaks":
        """A copy with every size moved."""

        def move(peaks: dict[str, list[Peak]]) -> dict[str, list[Peak]]:
            return {
                dye: [replace(p, position=round(p.position + shift, 2)) for p in found]
                for dye, found in peaks.items()
            }

        return DetectedPeaks(
            move(self.peaks),
            move(self.small),
            {
                dye: [p._replace(position=round(p.position + shift, 2)) for p in found]
                for dye, found in self.suppressed.items()
            },
            self.max_liz_intensity,
        )


def detect_peaks(
    smap: NDArray[np.float64],
    channels: dict[str, NDArray[np.float64]],
    config: GlobalConfig,
) -> DetectedPeaks:
    if len(smap) == 0:
        return DetectedPeaks()

    lowest = min(
        max(SMALLEST_PEAK, SMALL_PEAK * config.min_peak_height), config.min_peak_height
    )
    found = {
        dye: channel_peaks(
            smap, trace, LIZ_MIN_PEAK_HEIGHT if dye == "LIZ" else lowest, config
        )
        for dye, trace in channels.items()
    }
    # Spikes first, so that they are not taken for the source of pull-up.
    found, spikes = remove_spikes(found, smap, channels)
    found, pull_up = _suppress_pullup(found)
    result = DetectedPeaks()
    for dye, peaks in found.items():
        height = LIZ_MIN_PEAK_HEIGHT if dye == "LIZ" else config.min_peak_height
        result.peaks[dye] = [p for p in peaks if p.intensity >= height]
        result.small[dye] = [p for p in peaks if p.intensity < height]
        removed = [
            p for p in [*spikes[dye], *pull_up.get(dye, [])] if p.intensity >= height
        ]
        if removed:
            result.suppressed[dye] = removed
    result.max_liz_intensity = max(
        (p.intensity for p in result.peaks.get("LIZ", [])), default=0.0
    )
    return result


def channel_peaks(
    smap: NDArray[np.float64],
    trace: NDArray[np.float64],
    min_height: float,
    config: GlobalConfig,
    min_prominence: float | None = None,
) -> list[Peak]:
    """Every peak of one dye, in size order."""
    trace = trace[: len(smap)]
    limit = config.instrument_saturation_value
    runs = clipped_runs(trace, limit)
    peaks = []
    for run in runs:
        top = estimate_peak(smap, trace, run, limit)
        peaks.append(
            Peak(
                position=round(top.position, 2),
                intensity=round(top.height, 2),
                saturated=True,
                note="Saturated; height estimated from the sides of the peak.",
                corrected_intensity=round(top.height, 2),
                width=top.width,
                doubt=(
                    ""
                    if top.reliable
                    else "is saturated, and its true height can't be estimated"
                ),
            )
        )

    scans, _ = find_peaks(
        trace, height=min_height, distance=3, prominence=min_prominence
    )
    for scan in map(int, scans):
        # The top of a saturated peak is already one peak, however ragged it is.
        if any(first - 2 <= scan <= last + 2 for first, last in runs):
            continue
        height = round(float(trace[scan]), 2)
        peaks.append(
            Peak(
                round(float(smap[scan]), 2),
                height,
                corrected_intensity=height,
                width=round(width_at_half_height(smap, trace, scan), 3),
            )
        )
    return sorted(
        (p for p in peaks if p.position >= config.min_peak_position),
        key=lambda p: p.position,
    )


def _suppress_pullup(
    peaks: dict[str, list[Peak]],
) -> tuple[dict[str, list[Peak]], SuppressedPeaks]:
    """Take out small copies of a much taller peak in another dye."""
    kept: dict[str, list[Peak]] = {}
    suppressed: SuppressedPeaks = defaultdict(list)
    for dye, dye_peaks in peaks.items():
        kept[dye] = []
        for peak in dye_peaks:
            source = None if dye == "LIZ" else _pullup_source(peak, dye, peaks)
            if source is None:
                kept[dye].append(peak)
                continue
            source_dye, tall = source
            if peak.intensity <= PULLUP_RATIO * tall.intensity:
                suppressed[dye].append(RemovedPeak(peak.position, peak.intensity))
                continue
            peak.doubt = (
                f"may be pull-up from a saturated {source_dye} peak at the same size"
            )
            kept[dye].append(peak)
    return kept, dict(suppressed)


def _pullup_source(
    peak: Peak, dye: str, peaks: dict[str, list[Peak]]
) -> tuple[str, Peak] | None:
    """The tallest peak of another dye that could have leaked into this one."""
    sources = [
        (other, tall)
        for other, other_peaks in peaks.items()
        if other != dye
        for tall in other_peaks
        if abs(tall.position - peak.position)
        <= max(PULLUP_DISTANCE, tall.width / 2 if tall.saturated else 0.0)
        and peak.intensity
        <= tall.intensity * (PULLUP_RATIO_SATURATED if tall.saturated else PULLUP_RATIO)
    ]
    return max(sources, key=lambda source: source[1].intensity, default=None)

"""Tell dye spikes from DNA by their width.

A spike is a bubble, a dust particle or an electrical jump. It lasts a few scans, while
every DNA fragment spreads out on its way to the detector.
"""

import numpy as np
from numpy.typing import NDArray

from fla_pipeline.models.peak import SPIKE, TOO_NARROW, Peak, RemovedPeak

SPIKE_WIDTH = 0.5  # of the sample's usual peak width
TALLEST_PEAKS = 15  # of the size standard, which is DNA for certain
MIN_PEAKS = 5  # fewer can't tell the usual width
SAME_PLACE = 0.25  # bp between the same spike in two dyes
# A real peak under a spike still has this share of its height beside the spike.
SHOULDER = 0.1


def width_at_half_height(
    sizes: NDArray[np.float64], signal: NDArray[np.float64], scan: int
) -> float:
    """Full width in bp, measured between scans. Wide if it never falls to half."""
    half = signal[scan] / 2

    def crossing(step: int) -> float:
        i = scan
        while 0 <= i + step < len(signal) and signal[i + step] > half:
            i += step
        if not 0 <= i + step < len(signal):
            return float(sizes[i])
        inside, outside = signal[i], signal[i + step]
        share = (inside - half) / (inside - outside)
        return float(sizes[i] + share * (sizes[i + step] - sizes[i]))

    return crossing(1) - crossing(-1)


def usual_width(peaks: dict[str, list[Peak]]) -> float:
    """The width of this sample's DNA peaks, or 0 if there are too few to say."""
    standard = peaks.get("LIZ", [])
    others = [p for dye, found in peaks.items() if dye != "LIZ" for p in found]
    for group in (standard, others):
        tallest = sorted(group, key=lambda p: p.intensity, reverse=True)
        if len(tallest) >= MIN_PEAKS:
            return float(np.median([p.width for p in tallest[:TALLEST_PEAKS]]))
    return 0.0


def remove_spikes(
    peaks: dict[str, list[Peak]],
    sizes: NDArray[np.float64],
    channels: dict[str, NDArray[np.float64]],
) -> tuple[dict[str, list[Peak]], dict[str, list[RemovedPeak]]]:
    usual = usual_width(peaks)
    narrow = {
        dye: [p for p in found if p.width < SPIKE_WIDTH * usual]
        for dye, found in peaks.items()
    }
    kept: dict[str, list[Peak]] = {}
    removed: dict[str, list[RemovedPeak]] = {}
    for dye, found in peaks.items():
        kept[dye], removed[dye] = [], []
        for peak in found:
            if peak not in narrow[dye]:
                kept[dye].append(peak)
            elif beside := _height_beside(peak, sizes, channels[dye], usual):
                # The real peak is about twice as high as at half its width. That also
                # shows whether it is an allele, or only light from another dye.
                height = min(peak.intensity, round(2 * beside, 2))
                kept[dye].append(
                    Peak(
                        peak.position,
                        height,
                        corrected_intensity=height,
                        width=usual,
                        doubt="has a spike on top, so its height is uncertain",
                    )
                )
            else:
                elsewhere = any(
                    abs(p.position - peak.position) <= SAME_PLACE
                    for other, spikes in narrow.items()
                    if other != dye
                    for p in spikes
                )
                reason = SPIKE if elsewhere else TOO_NARROW
                removed[dye].append(RemovedPeak(peak.position, peak.intensity, reason))
    return kept, removed


def _height_beside(
    peak: Peak, sizes: NDArray[np.float64], signal: NDArray[np.float64], usual: float
) -> float:
    """The signal where a spike alone would be over, or 0 if there is nothing left."""
    signal = signal[: len(sizes)]
    beside = [
        signal[np.nanargmin(abs(sizes[: len(signal)] - (peak.position + side)))]
        for side in (-usual / 2, usual / 2)
    ]
    lowest = float(min(beside))
    return lowest if lowest >= SHOULDER * peak.intensity else 0.0

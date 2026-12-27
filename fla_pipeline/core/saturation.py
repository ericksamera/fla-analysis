"""Estimate the true top of a peak that was too bright for the detector."""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

MAX_CORRECTION = 5.0  # taller estimates rest on too little of the peak
FLANK_SCANS = 6
MAX_GAP = 2  # scans a clipped top may dip below the limit


@dataclass(frozen=True)
class SaturatedPeak:
    position: float
    height: float
    width: float  # full width at half height, 0 if unknown
    reliable: bool


def clipped_runs(signal: NDArray[np.float64], limit: float) -> list[tuple[int, int]]:
    """First and last scan of each stretch at or above the detector's limit."""
    runs: list[tuple[int, int]] = []
    for scan in map(int, np.flatnonzero(signal >= limit)):
        if runs and scan - runs[-1][1] <= MAX_GAP + 1:
            runs[-1] = (runs[-1][0], scan)
        else:
            runs.append((scan, scan))
    return runs


def _flank(signal: NDArray[np.float64], start: int, step: int, limit: float) -> list:
    """Scans going down one side of the peak, away from the clipped top."""
    scans: list[int] = []
    scan, previous = start + step, np.inf
    while 0 <= scan < len(signal) and len(scans) < FLANK_SCANS:
        value = signal[scan]
        if value >= previous or value < 0.05 * limit:
            break
        previous = value
        scans.append(scan)
        scan += step
    return scans


def estimate_peak(
    smap: NDArray[np.float64],
    signal: NDArray[np.float64],
    run: tuple[int, int],
    limit: float,
) -> SaturatedPeak:
    """Fit a bell curve to the unclipped sides only.

    The logarithm of a bell curve is a parabola, so no starting guess is needed.
    """
    first, last = run
    signal = signal[: len(smap)]
    observed = float(signal[first : last + 1].max())
    middle = float(smap[first] + smap[last]) / 2
    fallback = SaturatedPeak(middle, observed, 0.0, reliable=False)

    left = _flank(signal, first, -1, limit)
    right = _flank(signal, last, 1, limit)
    if len(left) < 2 or len(right) < 2:
        return fallback
    scans = [*left, *right]
    x, y = smap[scans] - middle, signal[scans]
    a, b, c = np.polyfit(x, np.log(y), 2, w=y)
    if a >= 0:
        return fallback
    center = float(-b / (2 * a))
    if not smap[first] - 0.5 <= middle + center <= smap[last] + 0.5:
        return fallback
    height = float(np.exp(min(c - b**2 / (4 * a), 50.0)))
    return SaturatedPeak(
        position=middle + center,
        height=min(max(height, observed), observed * MAX_CORRECTION),
        width=2.355 * float(np.sqrt(-1 / (2 * a))),
        reliable=height <= observed * MAX_CORRECTION,
    )

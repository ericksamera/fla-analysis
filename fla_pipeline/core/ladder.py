"""Learn where a marker's bins are from the peaks of all samples."""

from collections.abc import Iterable

import numpy as np

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import Ladder, MarkerConfig
from fla_pipeline.models.peak import Peak

MAX_STEP_ERROR = 0.05  # sized steps can differ this much from the true repeat
# The step is only learned with enough data; otherwise it is the repeat itself.
MIN_PEAKS_FOR_STEP = 12
MIN_BINS_FOR_STEP = 4


def learn_ladder(sizes: list[float], marker: MarkerConfig) -> Ladder | None:
    """Fit evenly spaced bins to measured sizes, ignoring those that do not fit.

    An earlier ladder keeps its names, so adding samples never renames alleles.
    """
    earlier = marker.active_ladder
    if not marker.binning_enabled or not marker.repeat_unit:
        return None
    if not sizes or (earlier and earlier.fixed):
        return earlier

    repeat = marker.repeat_unit
    middle = sum(marker.bins) / 2
    x = np.array(sizes) - middle
    steps = np.array([float(repeat)])
    learn_step = (
        len(x) >= MIN_PEAKS_FOR_STEP
        and len(set(np.round(x / repeat))) >= MIN_BINS_FOR_STEP
    )
    if learn_step:
        steps = repeat * np.linspace(1 - MAX_STEP_ERROR, 1 + MAX_STEP_ERROR, 81)

    # Score every spacing and starting point by how many sizes sit near a bin.
    tolerance = min(0.3, 0.15 * repeat)
    starts = np.arange(0, 1, 0.025)
    scores = np.zeros((len(steps), len(starts)))
    for row, step in enumerate(steps):
        phase = x[:, None] / step - starts
        distance = (phase - np.round(phase)) * step
        scores[row] = np.exp(-((distance / tolerance) ** 2) / 2).sum(axis=0)
    # Several spacings can fit a few alleles equally well: stay near the repeat.
    good = scores.max(axis=1) >= 0.98 * scores.max()
    row = int(np.argmin(np.where(good, abs(steps - repeat), np.inf)))
    step = float(steps[row])
    start = float(starts[int(scores[row].argmax())]) * step

    # Refine with the sizes that belong to a bin.
    bins = np.round((x - start) / step)
    close = abs(x - start - bins * step) <= 2 * tolerance
    if learn_step and len(set(bins[close])) >= MIN_BINS_FOR_STEP:
        slope, intercept = np.polyfit(bins[close], x[close], 1)
        if abs(slope / repeat - 1) <= MAX_STEP_ERROR:
            step, start = float(slope), float(intercept)
    elif close.any():
        start += float((x - start - bins * step)[close].mean())

    position = middle + start
    if earlier:
        name = earlier.bin_of(position)[0]
    else:
        name = round(position)
    return Ladder(
        position=round(position, 3), name=name, step=round(step, 4), repeat_unit=repeat
    )


def sizes_for_ladder(
    peaks: Iterable[Peak], marker: MarkerConfig, config: GlobalConfig
) -> list[float]:
    """One sample's clear peaks inside the marker's range."""
    low, high = marker.bins
    inside = [p for p in peaks if low - 0.5 <= p.position <= high + 0.5]
    tallest = max((p.intensity for p in inside), default=0.0)
    return [
        p.position
        for p in inside
        if p.intensity >= config.relative_peak_threshold * tallest
    ]

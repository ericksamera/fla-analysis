"""Learn how much a marker stutters from the peaks of all samples.

PCR sometimes skips a repeat, and rarely adds one, so an allele has a small peak beside
it. How small depends on the marker. Knowing it tells stutter from a second allele.
"""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray

from fla_pipeline.config.marker_config import MarkerConfig, Side, Stutter
from fla_pipeline.models.peak import Peak

FEWEST = 8  # alleles to learn from
REACH = 0.4  # bp around where stutter should be
SMALLEST_ALLELE = 0.3  # of the sample's tallest peak
# The usual spread above the typical share, by whichever is widest.
SPREADS = 4.0  # standard deviations
SHARE_OF_TYPICAL = 0.35
LEAST_ROOM = 0.04
# If more is typical, these are not stutter but pairs of alleles, or two loci.
MOST_STUTTER = 0.55
# PCR rarely adds a repeat, so more than this is another allele.
LONGER_IF_UNKNOWN = Side(typical=0.0, most=0.15, alleles=0)


@dataclass
class Shares:
    """Heights beside clear alleles, as a share of the allele."""

    shorter: list[float] = field(default_factory=list)
    longer: list[float] = field(default_factory=list)


def measure(
    peaks: Iterable[Peak],
    sizes: NDArray[np.float64],
    signal: NDArray[np.float64],
    marker: MarkerConfig,
) -> Shares:
    """What one sample shows. Read from the trace, as stutter is often no peak yet."""
    shares = Shares()
    ladder = marker.active_ladder
    step = ladder.step if ladder else float(marker.repeat_unit or 1)
    low, high = marker.bins
    if len(sizes) != len(signal) or step < 1.5:
        return shares
    near = (sizes >= low - 3 * step) & (sizes <= high + 3 * step)
    if near.sum() < 3:
        return shares
    sizes, signal = sizes[near], signal[near]
    base = float(np.median(signal))
    peaks = list(peaks)
    for peak in _alleles(peaks, marker, step):
        height = peak.intensity - base
        for offset, found in ((-step, shares.shorter), (step, shares.longer)):
            place = peak.position + offset
            # The estimated height where the detector was overloaded, else the trace.
            tall = [p.intensity for p in peaks if abs(p.position - place) <= REACH]
            beside = [*tall, *signal[abs(sizes - place) <= REACH]]
            if beside and height > 0:
                found.append(max(0.0, float(max(beside)) - base) / height)
    return shares


def _alleles(
    peaks: Iterable[Peak], marker: MarkerConfig, step: float
) -> Iterator[Peak]:
    """The tallest peak, and another one if it is clear of it."""
    low, high = marker.bins
    inside = [p for p in peaks if low - 0.5 <= p.position <= high + 0.5]
    inside.sort(key=lambda p: p.intensity, reverse=True)
    for peak in inside[:2]:
        first = inside[0]
        if peak.saturated and peak.doubt:
            continue  # its height could not be estimated
        if peak is first or (
            peak.intensity >= SMALLEST_ALLELE * first.intensity
            and abs(peak.position - first.position) > 2.5 * step
        ):
            yield peak


def learn_stutter(samples: Iterable[Shares], marker: MarkerConfig) -> Stutter | None:
    """What is usual for the marker, or what was known before if there is too little."""
    if marker.lists_peaks or (marker.repeat_unit or 1) < 2:
        return None
    samples = list(samples)
    shorter = _usual([share for s in samples for share in s.shorter])
    if shorter is None or shorter.typical > MOST_STUTTER:
        return marker.active_stutter
    longer = _usual([share for s in samples for share in s.longer])
    if longer is None or longer.most > LONGER_IF_UNKNOWN.most:
        longer = LONGER_IF_UNKNOWN
    return Stutter(repeat_unit=marker.repeat_unit or 1, shorter=shorter, longer=longer)


def _usual(shares: list[float]) -> Side | None:
    """The group of lowest shares. Higher ones have an allele at that place.

    It grows from the lowest quarter, because in a varied population a second allele one
    repeat away can be as common as none.
    """
    values = np.sort(np.array(shares))
    count = -(-len(values) // 4)
    while True:
        if not count:
            return None
        typical = float(np.median(values[:count]))
        spread = 1.48 * float(np.median(abs(values[:count] - typical)))
        most = typical + max(SPREADS * spread, SHARE_OF_TYPICAL * typical, LEAST_ROOM)
        fitting = int(np.searchsorted(values, most, side="right"))
        if fitting <= count:
            break
        count = fitting
    if count < FEWEST:
        return None
    return Side(typical=round(typical, 3), most=round(most, 3), alleles=count)

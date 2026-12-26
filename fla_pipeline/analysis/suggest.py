"""Work out a marker's range and repeat length from the peaks of all samples."""

from dataclasses import dataclass

import numpy as np

from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.peak_binner import ON_BIN
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import BLANK, Sample
from fla_pipeline.pools import markers_in
from fla_pipeline.project import Project

FEWEST_SAMPLES = 5
GAP = 15.0  # bp without peaks between two loci, or before a stray peak
RARE = 0.1  # of the samples; a group of peaks in fewer is not a locus
STRONG = 0.3  # of the sample's tallest peak in a group, to count as an allele
ROOM = 2  # repeats left free on both sides, for alleles not seen yet
UNKNOWN_REPEAT = 3  # for the room, if the repeat could not be found

SHORTEST_STEP, LONGEST_STEP = 1.6, 6.5  # bp from an allele to its stutter
STEP = 0.05
LEAST_STUTTER = 0.01  # of the allele
STANDS_OUT = 1.5  # times what is around it


@dataclass(frozen=True)
class Suggestion:
    low: int
    high: int
    repeat: int | None  # None if the stutter is too faint to tell
    samples: int  # with an allele in this range
    of: int
    outside: int = 0  # samples with an allele just outside the marker's own range

    def fits(self, marker: MarkerConfig) -> bool:
        """Whether the marker's own settings are as good."""
        low, high = marker.bins
        slack = ROOM * (self.repeat or UNKNOWN_REPEAT)
        return (
            self.repeat in (None, marker.repeat_unit)
            and low <= self.low + slack
            and high >= self.high - slack
            and high - low <= 2 * (self.high - self.low) + GAP
        )


def suggest_settings(project: Project, marker: MarkerConfig) -> Suggestion | None:
    """The locus in the marker's dye that is nearest to where the marker is now."""
    others = [m for m in project.markers if m is not marker]
    samples = [
        (sample, _free_peaks(sample, marker, others))
        for sample in project.samples.values()
        if marker.pool in ("", sample.pool) and sample.kind != BLANK
    ]
    if len(samples) < FEWEST_SAMPLES:
        return None
    found = [
        group
        for group in _groups([peaks for _, peaks in samples])
        if group.count >= max(FEWEST_SAMPLES, RARE * len(samples))
    ]
    if not found:
        return None
    low, high = marker.bins

    def distance(group: _Group) -> float:
        return max(group.low - high, low - group.high, 0)

    # In range, or else the nearest. Of several in range, the one in most samples.
    chosen = min(found, key=lambda group: (distance(group), -group.count))
    alleles = [
        (sample, max(inside, key=lambda p: p.intensity))
        for sample, peaks in samples
        if (inside := [p for p in peaks if chosen.low <= p.position <= chosen.high])
    ]
    outside = sum(
        any(
            p.intensity >= STRONG * tallest.intensity
            and chosen.low <= p.position <= chosen.high
            and not low - ON_BIN <= p.position <= high + ON_BIN
            for p in _free_peaks(sample, marker, others)
        )
        for sample, tallest in alleles
    )
    repeat = _repeat_from_stutter(alleles, marker.channel)
    room = ROOM * (repeat or UNKNOWN_REPEAT)
    start, end = int(chosen.low - room), int(np.ceil(chosen.high + room))
    # Leave the neighbors their own range.
    for other in others:
        if other.channel != marker.channel or other.pool not in ("", marker.pool):
            continue
        if other.bins[1] < chosen.low:
            start = max(start, other.bins[1] + 1)
        elif other.bins[0] > chosen.high:
            end = min(end, other.bins[0] - 1)
    start = max(start, min(project.config.min_peak_position, int(chosen.low)))
    return Suggestion(start, end, repeat, chosen.count, len(samples), outside)


def _free_peaks(
    sample: Sample, marker: MarkerConfig, others: list[MarkerConfig]
) -> list[Peak]:
    """Peaks of the marker's dye that belong to no other marker."""
    taken = [
        m.bins for m in markers_in(others, sample.pool) if m.channel == marker.channel
    ]
    return [
        peak
        for peak in (sample.peaks or {}).get(marker.channel, [])
        if not any(low <= peak.position <= high for low, high in taken)
    ]


@dataclass(frozen=True)
class _Group:
    low: float
    high: float
    count: int  # samples


def _groups(samples: list[list[Peak]]) -> list[_Group]:
    """Where the samples have their alleles, with a wide gap between the groups.

    Peaks that are small for their group are left out, so that stutter and noise don't
    widen the range.
    """
    sizes = sorted(p.position for peaks in samples for p in peaks)
    breaks = [i for i in range(1, len(sizes)) if sizes[i] - sizes[i - 1] > GAP]
    groups = []
    for part in np.split(np.array(sizes), breaks):
        if not len(part):
            continue
        strong, count = [], 0
        for peaks in samples:
            inside = [p for p in peaks if part[0] <= p.position <= part[-1]]
            if not inside:
                continue
            count += 1
            tallest = max(p.intensity for p in inside)
            strong += [p.position for p in inside if p.intensity >= STRONG * tallest]
        groups.append(_Group(min(strong), max(strong), count))
    return groups


def _repeat_from_stutter(alleles: list[tuple[Sample, Peak]], dye: str) -> int | None:
    """How much shorter than its allele the stutter is.

    Every sample has stutter at the same distance. Other alleles are at a different
    distance in each, so the typical sample shows the stutter alone.
    """
    distances = np.arange(1.0, LONGEST_STEP + 1, STEP)
    profiles = []
    for sample, allele in alleles:
        trace = sample.trace
        signal = trace.channels.get(dye) if trace else None
        if trace is None or signal is None or len(signal) != len(trace.smap):
            continue
        near = abs(trace.smap - allele.position) <= 30
        if near.sum() < 3:
            continue
        sizes, heights = trace.smap[near], signal[near]
        base = float(np.median(heights))
        shares = np.interp(allele.position - distances, sizes, heights - base)
        profiles.append(shares / allele.intensity)
    if len(profiles) < FEWEST_SAMPLES:
        return None
    typical = np.median(profiles, axis=0)
    best: tuple[float, float] | None = None
    for i, distance in enumerate(distances):
        if not SHORTEST_STEP <= distance <= LONGEST_STEP:
            continue
        window = typical[max(0, i - 8) : i + 9]  # 0.4 bp to both sides
        if typical[i] < window.max() or typical[i] < LEAST_STUTTER:
            continue
        if typical[i] < STANDS_OUT * max(window[0], window[-1], 0):
            continue
        if best is None or typical[i] > best[0]:
            best = (float(typical[i]), float(distance))
    return round(best[1]) if best else None

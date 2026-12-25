"""Give a marker's peaks their allele names and set aside those that do not count."""

from collections.abc import Iterable
from dataclasses import dataclass, field, replace

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.peak import Peak

ON_BIN = 0.5  # bp from the center of a bin
SPLIT_DISTANCE = 1.5  # bp; closer peaks are usually one allele with and without +A


@dataclass
class BinnedPeaks:
    """Positions are allele names; `faint` peaks were too small to count."""

    kept: list[Peak] = field(default_factory=list)
    faint: list[Peak] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)


def reading_range(marker: MarkerConfig, config: GlobalConfig) -> tuple[float, float]:
    """The marker's range plus the margin in which peaks are still read."""
    margin = config.bin_extend * (marker.repeat_unit or 1) + ON_BIN
    return marker.bins[0] - margin, marker.bins[1] + margin


def bin_reach(marker: MarkerConfig) -> float:
    """How far from a bin's center a peak still belongs to it."""
    if not marker.lists_peaks:
        return ON_BIN
    # A list only asks whether something is there, so peaks 1 bp apart count once.
    return max(ON_BIN, min(SPLIT_DISTANCE, 0.3 * (marker.repeat_unit or 1)))


def allele_name(size: float, marker: MarkerConfig) -> tuple[int, bool]:
    """The allele at a measured size, and whether it is on one of the bins."""
    ladder = marker.active_ladder
    if ladder is None:
        return round(size), True
    name, offset = ladder.bin_of(size)
    if abs(offset) <= bin_reach(marker):
        return name, True
    return name + round(offset), False


def name_peaks(
    peaks: Iterable[Peak], marker: MarkerConfig, config: GlobalConfig
) -> dict[int, Peak]:
    """The tallest peak for each allele name within reach of the marker."""
    low, high = reading_range(marker, config)
    named: dict[int, Peak] = {}
    for peak in sorted(peaks, key=lambda p: p.intensity, reverse=True):
        if low <= peak.position <= high:
            named.setdefault(allele_name(peak.position, marker)[0], peak)
    return named


def bin_peaks(
    peaks: list[Peak], marker: MarkerConfig, config: GlobalConfig
) -> BinnedPeaks:
    named = name_peaks(peaks, marker, config)
    if not named:
        return BinnedPeaks(flags=[f"No peaks in range for {marker.marker}."])

    result = BinnedPeaks()
    threshold = config.relative_peak_threshold * max(
        p.intensity for p in named.values()
    )
    for name, peak in named.items():  # tallest first
        binned = replace(peak, position=float(name), doubt=_doubt(peak, name, marker))
        if peak.intensity < threshold:
            result.faint.append(binned)
            continue
        taller = next(
            (
                p
                for p in result.kept
                if (marker.repeat_unit or 1) > 1
                and abs(named[int(p.position)].position - peak.position)
                < SPLIT_DISTANCE
            ),
            None,
        )
        if taller is None:
            result.kept.append(binned)
        else:
            taller.doubt = _join(
                taller.doubt, f"has another peak right beside it, at {peak.position} bp"
            )

    if result.faint:
        result.flags.append(
            f"{len(result.faint)} peak(s) below "
            f"{config.relative_peak_threshold:.0%} of the tallest were ignored."
        )
    return result


def _doubt(peak: Peak, name: int, marker: MarkerConfig) -> str:
    doubt = peak.doubt
    if not allele_name(peak.position, marker)[1]:
        doubt = _join(doubt, "falls between the bins")
    low, high = marker.bins
    if not low - ON_BIN <= peak.position <= high + ON_BIN:
        doubt = _join(doubt, f"is outside the marker's range ({low}-{high})")
    return doubt


def _join(first: str, second: str) -> str:
    return f"{first}, and {second}" if first else second

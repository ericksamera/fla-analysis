"""Give a marker's peaks their allele names and set aside those that do not count."""

from collections.abc import Iterable
from dataclasses import dataclass, field, replace

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import Ladder, MarkerConfig
from fla_pipeline.models.peak import Peak

ON_BIN = 0.5  # bp from the center of a bin
SPLIT_DISTANCE = 1.5  # bp; closer peaks are usually one allele with and without +A
EXTRA_BASE = 1.0  # bp
STRONG = 0.3  # of the tallest peak, to count as a possible allele
READ_BEYOND = 2  # repeats outside the range are still read, but always reviewed
SPLIT_SHARE = 0.1  # of the taller peak, to count as its other half


@dataclass
class BinnedPeaks:
    """Positions are allele names; `faint` peaks were too small to count."""

    kept: list[Peak] = field(default_factory=list)
    faint: list[Peak] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)


def reading_range(marker: MarkerConfig, config: GlobalConfig) -> tuple[float, float]:
    """The marker's range plus the margin in which peaks are still read."""
    margin = READ_BEYOND * (marker.repeat_unit or 1) + ON_BIN
    # Shorter peaks are never read, so there is nothing to see below that.
    shortest = min(config.min_peak_position, marker.bins[0])
    return max(marker.bins[0] - margin, shortest), marker.bins[1] + margin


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
    if _lacks_a_base(size, marker, ladder):
        return ladder.bin_of(size + EXTRA_BASE)[0], True
    return name + round(offset), False


def _lacks_a_base(size: float, marker: MarkerConfig, ladder: Ladder) -> bool:
    return (
        marker.reads_longer
        and abs(ladder.bin_of(size)[1]) > ON_BIN
        and abs(ladder.bin_of(size + EXTRA_BASE)[1]) <= ON_BIN
    )


def bin_offset(size: float, marker: MarkerConfig) -> float:
    """How far a peak is from where its allele should be."""
    ladder = marker.active_ladder
    if ladder is None:
        return 0.0
    if _lacks_a_base(size, marker, ladder):
        size += EXTRA_BASE
    return ladder.bin_of(size)[1]


def split_partner(
    peak: Peak, peaks: Iterable[Peak], share: float = SPLIT_SHARE
) -> Peak | None:
    """The tallest peak about 1 bp away, if it is tall enough to be the other half."""
    beside = [
        p
        for p in peaks
        if 0.5 <= abs(p.position - peak.position) < SPLIT_DISTANCE
        and p.intensity >= share * peak.intensity
    ]
    return max(beside, key=lambda p: p.intensity, default=None)


def split_peaks(
    peaks: Iterable[Peak], marker: MarkerConfig, config: GlobalConfig, share: float
) -> tuple[Peak, Peak] | None:
    """The two halves of this sample's tallest peak, shorter one first, if it is split."""
    low, high = reading_range(marker, config)
    inside = [p for p in peaks if low <= p.position <= high]
    if not inside or (marker.repeat_unit or 1) < 2:
        return None
    tallest = max(inside, key=lambda p: p.intensity)
    partner = split_partner(tallest, inside, share)
    if partner is None:
        return None
    first, second = sorted((tallest, partner), key=lambda p: p.position)
    return first, second


def full_length(
    peaks: Iterable[Peak], marker: MarkerConfig, config: GlobalConfig
) -> float | None:
    halves = split_peaks(peaks, marker, config, SPLIT_SHARE)
    return halves[1].position if halves else None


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
    threshold = STRONG * max(p.intensity for p in named.values())
    for name, peak in named.items():  # tallest first
        binned = replace(
            peak, position=float(name), doubt=_doubt(peak, name, marker, peaks)
        )
        if peak.intensity < threshold:
            result.faint.append(binned)
            continue
        taller = next(
            (
                p
                for p in result.kept
                if (marker.repeat_unit or 1) > 1
                and marker.split_peaks != "separate"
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
            f"{STRONG:.0%} of the tallest were ignored."
        )
    return result


def _doubt(peak: Peak, name: int, marker: MarkerConfig, peaks: list[Peak]) -> str:
    doubt = peak.doubt
    ladder = marker.active_ladder
    partner = split_partner(peak, peaks)
    if ladder and _lacks_a_base(peak.position, marker, ladder):
        if partner is None or partner.position < peak.position:
            doubt = _join(
                doubt,
                f"was measured 1 bp shorter, at {peak.position:.1f}, with none "
                "at the full length",
            )
    elif marker.split_peaks == "separate" and partner:
        pass  # one of the two is always between the bins
    elif not allele_name(peak.position, marker)[1]:
        doubt = _join(doubt, "falls between the bins")
    low, high = marker.bins
    if not low - ON_BIN <= peak.position <= high + ON_BIN:
        doubt = _join(doubt, f"is outside the marker's range ({low}-{high})")
    return doubt


def _join(first: str, second: str) -> str:
    return f"{first}, and {second}" if first else second

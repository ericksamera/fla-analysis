"""Tell stutter from alleles, and judge a pair of alleles."""

from collections.abc import Iterable
from dataclasses import dataclass
from math import exp

from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.peak import Peak

MOST_CONFIDENT = 0.95  # for a call nobody has looked at
ON_PLACE = 0.5  # bp from where stutter should be

# A second allele is at least about this tall beside the other one. What the other
# one's stutter adds comes on top of it.
SECOND_ALLELE = 0.4

# For markers whose stutter could not be learned:
STUTTER_LIMIT = 0.85  # of the allele; taller is an allele itself
MOST_STEPS = 9  # repeats between two alleles that can still look like stutter

# What lowers the confidence of a pair.
PENALTY_WEIGHT = 0.75
WEAK_SIGNAL = 1.25  # times the size standard
WEAK_SIGNAL_COST = 0.25


@dataclass(frozen=True)
class ExpectedStutter:
    """Heights to expect at a peak's place from the taller peaks beside it."""

    parent: Peak  # the tallest of them
    typical: float
    most: float

    @property
    def second_allele(self) -> float:
        """From this height on, only a second allele explains the peak."""
        return max(self.most, self.typical + SECOND_ALLELE * self.parent.intensity)

    def explains(self, peak: Peak) -> bool:
        """Whether the peak is nearer to stutter than to a second allele."""
        return peak.intensity <= (self.most + self.second_allele) / 2

    def is_unsure(self, peak: Peak) -> bool:
        return self.most < peak.intensity < self.second_allele


def expected_stutter(
    peak: Peak, peaks: Iterable[Peak], marker: MarkerConfig
) -> ExpectedStutter | None:
    """What was learned about the marker, applied to one peak. None if it is no use."""
    learned = marker.active_stutter
    if learned is None:
        return None
    parents, typical, most = [], 0.0, 0.0
    for other in peaks:
        distance = other.position - peak.position
        if (
            other.intensity <= peak.intensity
            or abs(abs(distance) - learned.repeat_unit) > ON_PLACE
        ):
            continue
        side = learned.shorter if distance > 0 else learned.longer
        parents.append(other)
        typical += side.typical * other.intensity
        most += side.most * other.intensity
    if not parents:
        return None
    return ExpectedStutter(max(parents, key=lambda p: p.intensity), typical, most)


def stutter_parent(peak: Peak, peaks: list[Peak], marker: MarkerConfig) -> Peak | None:
    """The taller peak that this one is likely stutter of, if any."""
    if marker.active_stutter:
        expected = expected_stutter(peak, peaks, marker)
        return expected.parent if expected and expected.explains(peak) else None
    for parent in peaks:
        if parent.intensity <= peak.intensity:
            continue
        distance = parent.position - peak.position
        if abs(distance - (marker.repeat_unit or 1)) <= ON_PLACE:
            is_stutter = peak.intensity <= STUTTER_LIMIT * parent.intensity
            return parent if is_stutter else None
    return None


def stutter_confidence(share: float) -> float:
    """Confidence that a peak is stutter, where that could not be learned.

    Falls as the peak grows: at about 47% of its parent it drops below the default
    review threshold of 0.8, because it could be a true allele.
    """
    return round(MOST_CONFIDENT - 0.9 * max(0.0, share - 0.3), 3)


def judge_pair(
    tallest: Peak,
    second: Peak,
    peaks: list[Peak],
    marker: MarkerConfig,
    max_liz_intensity: float = 0.0,
) -> tuple[float, list[str]]:
    """How sure it is that these two are the alleles, and why not surer."""
    reasons, costs = [], []
    share = second.intensity / tallest.intensity
    distance = abs(tallest.position - second.position)

    cost = _like_stutter(distance, share, marker)
    if cost > 0:
        reasons.append(
            f"Peaks are {distance:.0f} bp apart and the smaller is {share:.0%} of the "
            "larger, so it could be stutter."
            if marker.repeat_unit
            else "Repeat unit unknown; default 0.5 likelihood."
        )
        costs.append((cost, "Stutter ambiguity"))
    cost = _other_tall_peaks(peaks, tallest, second, marker)
    if cost > 0:
        costs.append((cost, "Distracting secondary peaks"))
    total = sum(cost for cost, _ in costs)
    confidence = min(round(exp(-PENALTY_WEIGHT * total), 3), MOST_CONFIDENT)

    if max_liz_intensity:
        signal = second.intensity / max_liz_intensity
        if signal < WEAK_SIGNAL:
            missing = (WEAK_SIGNAL - signal) * WEAK_SIGNAL_COST
            confidence = max(0.0, confidence - missing)
            reasons.append(
                f"Weak signal: {signal:.2f}x the size standard, "
                f"expected at least {WEAK_SIGNAL}x."
            )
    return confidence, reasons + [f"{why} (-{cost:.2f})" for cost, why in costs]


def _like_stutter(distance: float, share: float, marker: MarkerConfig) -> float:
    if marker.active_stutter:
        return 0.0  # stutter was set aside before, by what is usual here
    if not marker.repeat_unit:
        return 0.5
    # Stutter halves with each repeat, and a small peak is more likely to be stutter.
    closeness = max(
        max(0.0, 1.0 - abs(distance - steps * marker.repeat_unit) / ON_PLACE)
        * 0.5 ** (steps - 1)
        for steps in range(1, MOST_STEPS + 1)
    )
    return closeness * max(0.0, 1.0 - share / STUTTER_LIMIT)


def _other_tall_peaks(
    peaks: list[Peak], tallest: Peak, second: Peak, marker: MarkerConfig
) -> float:
    """More for each peak that is neither of the two, nor stutter, but nearly as tall."""
    cost = 0.0
    for peak in peaks:
        if min(abs(peak.position - p.position) for p in (tallest, second)) < 1:
            continue
        if stutter_parent(peak, peaks, marker):
            continue
        nearest = min(
            (second, tallest), key=lambda p: abs(peak.intensity - p.intensity)
        )
        share = peak.intensity / nearest.intensity
        if share >= 0.5:
            cost += min((share - 0.5) / 0.6, 1.0) * 0.2
    return min(cost, 1.0)

from collections.abc import Iterable
from dataclasses import dataclass

from fla_pipeline.calling.qc_score import QCScore
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak

# A second allele is at least about this tall beside the other one. What the other
# one's stutter adds comes on top of it.
SECOND_ALLELE = 0.4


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
    peak: Peak, peaks: Iterable[Peak], marker: MarkerConfig, tolerance: float = 0.5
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
            or abs(abs(distance) - learned.repeat_unit) > tolerance
        ):
            continue
        side = learned.shorter if distance > 0 else learned.longer
        parents.append(other)
        typical += side.typical * other.intensity
        most += side.most * other.intensity
    if not parents:
        return None
    return ExpectedStutter(max(parents, key=lambda p: p.intensity), typical, most)


class GenotypeEvaluator:
    def __init__(
        self, config: GlobalConfig, marker: MarkerConfig, max_liz_intensity: float = 0.0
    ) -> None:
        self.config = config
        self.marker = marker
        self.qc = QCScore(config)
        self.qc_flags: list[str] = []
        self.max_liz_intensity = max_liz_intensity

    def evaluate_pair(
        self, pk1: Peak, pk2: Peak, all_peaks: list[Peak]
    ) -> GenotypeResult:
        # Each candidate pairing must be scored independently.
        self.qc = QCScore(self.config)
        self.qc_flags = []
        pos1, pos2 = round(pk1.position), round(pk2.position)
        alleles = sorted([pos1, pos2])
        ratio = min(pk1.intensity, pk2.intensity) / max(pk1.intensity, pk2.intensity)
        distance = abs(pk1.position - pk2.position)

        stutter_score, stutter_note = self.stutter_likelihood(distance, ratio)
        if stutter_score < 1.0:
            self.qc.add(
                1.0 - stutter_score,
                "Stutter ambiguity",
                weight=self.config.stutter_weight,
            )
            self.qc_flags.append(stutter_note)

        if self.is_probable_stutter(pk2, all_peaks):
            self.qc.add(
                0.50,
                "Minor peak resembles stutter ladder",
                weight=self.config.stutter_weight,
            )
            self.qc_flags.append(
                "Minor peak may be part of stutter ladder; suppressing heterozygote call."
            )

        penalty = self.detect_distracting_peaks(all_peaks, pk1, pk2)
        if penalty > 0:
            self.qc.add(
                penalty, "Distracting secondary peaks", weight=self.config.ratio_weight
            )

        confidence = min(self.qc.compute_confidence(), 0.95)

        if self.max_liz_intensity:
            allele_peak_min = min(pk1.intensity, pk2.intensity)
            liz_ratio = allele_peak_min / self.max_liz_intensity
            threshold_ratio = self.config.liz_peak_penalty_ratio

            if liz_ratio < threshold_ratio:
                penalty = (threshold_ratio - liz_ratio) * 0.25  # scale the penalty
                confidence = max(0.0, confidence - penalty)
                self.qc_flags.append(
                    f"Weak signal: {liz_ratio:.2f}x the size standard, "
                    f"expected at least {threshold_ratio}x."
                )

        return GenotypeResult(
            marker=self.marker.marker,
            alleles=alleles,
            confidence=confidence,
            strategy="probabilistic",
            qc_flags=self.qc_flags + self.qc.summary_flags(),
        )

    def stutter_likelihood(self, distance: float, ratio: float) -> tuple[float, str]:
        if self.marker.active_stutter:
            return 1.0, ""  # stutter was set aside before, by what is usual here
        if not self.marker.repeat_unit:
            return 0.5, "Repeat unit unknown; default 0.5 likelihood."

        expected_dist = self.marker.repeat_unit
        tolerance = self.config.stutter_tolerance or 1.0
        ratio_thresh = self.config.stutter_ratio_threshold or 0.15
        decay = self.config.stutter_step_decay or 0.5

        repeat_steps = [expected_dist * i for i in range(1, 10)]
        penalties = []

        for i, step in enumerate(repeat_steps):
            closeness = max(0.0, 1.0 - abs(distance - step) / tolerance)
            decay_weight = decay**i
            penalties.append(closeness * decay_weight)

        total_closeness = max(penalties, default=0.0)

        ratio_penalty = max(0.0, 1.0 - min(ratio / ratio_thresh, 1.0))
        adjusted_penalty = total_closeness * ratio_penalty

        stutter_score = 1.0 - adjusted_penalty

        note = (
            f"Peaks are {distance:.0f} bp apart and the smaller is {ratio:.0%} of the "
            "larger, so it could be stutter."
        )
        return stutter_score, note

    def is_probable_stutter(self, candidate: Peak, peaks: list[Peak]) -> bool:
        return self.stutter_parent(candidate, peaks) is not None

    @staticmethod
    def stutter_call_confidence(ratio: float) -> float:
        """Confidence that a stutter-like peak really is stutter.

        Falls as the peak grows: at about 47% of its parent it drops below the
        default review threshold of 0.8, because it could be a true allele.
        """
        return round(0.95 - 0.9 * max(0.0, ratio - 0.3), 3)

    def stutter_parent(self, candidate: Peak, peaks: list[Peak]) -> Peak | None:
        """Return the taller peak that `candidate` is likely stutter of, if any."""
        repeat_unit = self.marker.repeat_unit or 1.0
        tolerance = self.config.stutter_tolerance
        intensity_threshold = self.config.stutter_ratio_threshold
        direction = self.marker.stutter_direction or "both"
        if self.marker.active_stutter:
            expected = expected_stutter(candidate, peaks, self.marker, tolerance)
            explained = expected is not None and expected.explains(candidate)
            return expected.parent if expected and explained else None

        for parent in peaks:
            if parent.intensity <= candidate.intensity:
                continue

            offset = parent.position - candidate.position
            if direction == "left" and offset <= 0:
                continue
            elif direction == "right" and offset >= 0:
                continue
            elif direction not in {"left", "right", "both"}:
                continue

            if abs(offset - repeat_unit) <= tolerance:
                ratio = candidate.intensity / parent.intensity
                if ratio > intensity_threshold:
                    return None
                return parent
        return None

    def detect_distracting_peaks(
        self, peaks: list[Peak], major: Peak, minor: Peak
    ) -> float:
        penalty = 0.0
        for p in peaks:
            if p is major or p is minor:
                continue
            if (
                abs(p.position - major.position) < 1
                or abs(p.position - minor.position) < 1
            ):
                continue

            if self.is_probable_stutter(p, peaks):
                continue

            base = (
                major.intensity
                if abs(p.intensity - major.intensity)
                < abs(p.intensity - minor.intensity)
                else minor.intensity
            )
            ratio = p.intensity / base if base > 0 else 0

            if ratio < 0.5:
                continue

            scaled_penalty = min((ratio - 0.5) / 0.6, 1.0) * 0.2
            penalty += scaled_penalty

        return min(penalty, 1.0)

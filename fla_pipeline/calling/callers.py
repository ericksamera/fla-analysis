"""Strategies that turn one marker's peaks into a genotype."""

from __future__ import annotations

from abc import ABC, abstractmethod
from collections.abc import Callable
from typing import TypeVar

from fla_pipeline.calling.evaluator import GenotypeEvaluator
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import TOO_MANY, GenotypeResult
from fla_pipeline.models.peak import Peak

DIPLOID_STRATEGY_REGISTRY: dict[str, type[BaseDiploidCaller]] = {}
CallerType = TypeVar("CallerType", bound="BaseDiploidCaller")


def register_diploid_strategy(
    name: str,
) -> Callable[[type[CallerType]], type[CallerType]]:
    def decorator(cls: type[CallerType]) -> type[CallerType]:
        cls.name = name
        DIPLOID_STRATEGY_REGISTRY[name] = cls
        return cls

    return decorator


def get_diploid_caller(strategy_name: str) -> BaseDiploidCaller:
    caller_cls = DIPLOID_STRATEGY_REGISTRY.get(strategy_name)
    if not caller_cls:
        raise ValueError(f"Unknown diploid strategy: {strategy_name}")
    return caller_cls()


class BaseDiploidCaller(ABC):
    name: str  # set by register_diploid_strategy
    single_peak_is_homozygous = True

    def call_genotype(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        """Handle the cases every strategy shares, then defer to `_call`."""
        if not peaks:
            return GenotypeResult.no_call(marker.marker, self.name, "No peaks to call.")
        peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)
        if len(peaks) == 1 and self.single_peak_is_homozygous:
            return self.homozygote(marker, peaks[0])
        return self._call(peaks, marker, config, max_liz_intensity)

    @abstractmethod
    def _call(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float,
    ) -> GenotypeResult:
        """Call a genotype from one or more peaks, tallest first."""

    def homozygote(
        self, marker: MarkerConfig, peak: Peak, note: str = ""
    ) -> GenotypeResult:
        pos = round(peak.position)
        return GenotypeResult(
            marker=marker.marker,
            alleles=[pos, pos],
            confidence=0.95,
            strategy=self.name,
            qc_flags=["Only one peak; homozygous call." + (" " + note if note else "")],
        )


@register_diploid_strategy("probabilistic")
class ProbabilisticCaller(BaseDiploidCaller):
    def _call(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float,
    ) -> GenotypeResult:
        evaluator = GenotypeEvaluator(
            config, marker, max_liz_intensity=max_liz_intensity
        )

        # Set likely stutter aside before pairing, so it is never called as an allele.
        candidates: list[Peak] = []
        stutter_flags: list[str] = []
        stutter_confidence = 0.95
        for peak in peaks:
            parent = evaluator.stutter_parent(peak, peaks)
            if parent is None:
                candidates.append(peak)
                continue
            ratio = peak.intensity / parent.intensity
            # What was learned says itself whether a peak is unusual; see doubts.py.
            if not marker.active_stutter:
                stutter_confidence = min(
                    stutter_confidence, evaluator.stutter_call_confidence(ratio)
                )
            stutter_flags.append(
                f"Possible stutter: check the {peak.position:.0f} bp peak "
                f"({ratio:.0%} of the {parent.position:.0f} bp peak)."
            )

        if len(candidates) > 2:
            result = GenotypeResult.no_call(
                marker.marker,
                self.name,
                f"{len(peaks)} strong peaks, and at least {len(candidates)} of them "
                "are not stutter. A diploid has at most 2 alleles.",
            )
            result.metadata[TOO_MANY] = len(candidates)
            return result

        if len(candidates) == 1:
            pos = round(candidates[0].position)
            return GenotypeResult(
                marker=marker.marker,
                alleles=[pos, pos],
                confidence=stutter_confidence,
                strategy=self.name,
                qc_flags=[*stutter_flags, "Called homozygous."],
            )

        top_n = min(10, len(candidates))

        results = []
        for j in range(1, top_n):
            pk1, pk2 = candidates[0], candidates[j]
            if abs(pk1.position - pk2.position) < 0.25:
                continue

            result = evaluator.evaluate_pair(pk1, pk2, peaks)
            result.confidence = min(result.confidence, stutter_confidence)
            result.qc_flags = stutter_flags + result.qc_flags
            results.append(result)

        results.sort(key=lambda r: r.confidence, reverse=True)

        best = results[0] if results else None
        second = results[1] if len(results) > 1 else None

        if best and second and abs(best.confidence - second.confidence) < 0.075:
            best.confidence = max(0.0, round(best.confidence - 0.25, 3))
            best.qc_flags.append("Another pair of peaks fits nearly as well.")

        return best or self.homozygote(
            marker, peaks[0], note="No confident pairing found."
        )


@register_diploid_strategy("strict_stutter")
class StrictStutterCaller(BaseDiploidCaller):
    def _call(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float,
    ) -> GenotypeResult:
        major = peaks[0]
        minor = peaks[1]
        ratio = minor.intensity / major.intensity
        distance = abs(major.position - minor.position)
        is_stutter_like = (
            marker.repeat_unit
            and distance == marker.repeat_unit
            and ratio <= config.stutter_ratio_threshold
        )

        if is_stutter_like:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[round(major.position)] * 2,
                confidence=0.90,
                strategy=self.name,
                qc_flags=[
                    f"Minor peak ({minor.position:.1f}) may be stutter; homozygous call."
                ],
            )

        return GenotypeResult(
            marker=marker.marker,
            alleles=sorted([round(major.position), round(minor.position)]),
            confidence=0.80,
            strategy=self.name,
            qc_flags=[f"Minor peak included (ratio = {ratio:.2f})."],
        )


@register_diploid_strategy("lenient_ratio")
class LenientRatioCaller(BaseDiploidCaller):
    def _call(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float,
    ) -> GenotypeResult:
        major = peaks[0]
        minor = peaks[1]
        ratio = minor.intensity / major.intensity
        threshold = config.relative_peak_threshold

        if ratio >= threshold:
            return GenotypeResult(
                marker=marker.marker,
                alleles=sorted([round(major.position), round(minor.position)]),
                confidence=0.85,
                strategy=self.name,
                qc_flags=[f"Calling heterozygote (ratio = {ratio:.2f})."],
            )
        else:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[round(major.position)] * 2,
                confidence=0.80,
                strategy=self.name,
                qc_flags=[
                    f"Minor peak below threshold (ratio = {ratio:.2f}); homozygous call."
                ],
            )


@register_diploid_strategy("haploid")
class HaploidCaller(BaseDiploidCaller):
    single_peak_is_homozygous = False

    def _call(
        self,
        peaks: list[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float,
    ) -> GenotypeResult:
        return GenotypeResult(
            marker=marker.marker,
            alleles=[round(peaks[0].position)],
            confidence=1.0,
            strategy=self.name,
            qc_flags=["Haploid call from major peak."],
        )

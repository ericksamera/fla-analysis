# fla_pipeline/strategies/diploid.py

from __future__ import annotations

from abc import ABC, abstractmethod
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.utils.evaluator import GenotypeEvaluator
from typing import Callable, List, TypeVar

DIPLOID_STRATEGY_REGISTRY: dict[str, type[BaseDiploidCaller]] = {}
CallerType = TypeVar("CallerType", bound="BaseDiploidCaller")


def register_diploid_strategy(
    name: str,
) -> Callable[[type[CallerType]], type[CallerType]]:
    def decorator(cls: type[CallerType]) -> type[CallerType]:
        DIPLOID_STRATEGY_REGISTRY[name] = cls
        return cls

    return decorator


def get_diploid_caller(strategy_name: str) -> BaseDiploidCaller:
    caller_cls = DIPLOID_STRATEGY_REGISTRY.get(strategy_name)
    if not caller_cls:
        raise ValueError(f"Unknown diploid strategy: {strategy_name}")
    return caller_cls()


class BaseDiploidCaller(ABC):
    @abstractmethod
    def call_genotype(
        self,
        peaks: List[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        """Call a genotype using the common pipeline strategy interface."""
        raise NotImplementedError

    def fallback_homozygote(
        self, marker: MarkerConfig, peaks: List[Peak], strategy: str, note: str = ""
    ) -> GenotypeResult:
        pos = round(peaks[0].position)
        return GenotypeResult(
            marker=marker.marker,
            alleles=[pos, pos],
            confidence=0.95,
            strategy=strategy,
            qc_flags=["Only one peak; homozygous call." + (" " + note if note else "")],
        )


@register_diploid_strategy("probabilistic")
class ProbabilisticCaller(BaseDiploidCaller):

    def call_genotype(
        self,
        peaks: List[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        if not peaks:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[],
                strategy="probabilistic",
                qc_flags=["No peaks to call."],
            )

        peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)

        if len(peaks) == 1:
            return self.fallback_homozygote(marker, peaks, "probabilistic")

        evaluator = GenotypeEvaluator(
            config, marker, max_liz_intensity=max_liz_intensity
        )
        top_n = min(10, len(peaks))

        results = []
        for j in range(1, top_n):
            pk1, pk2 = peaks[0], peaks[j]
            if abs(pk1.position - pk2.position) < 0.25:
                continue

            result = evaluator.evaluate_pair(pk1, pk2, peaks)
            results.append(result)

        results.sort(key=lambda r: r.confidence, reverse=True)

        best = results[0] if results else None
        second = results[1] if len(results) > 1 else None

        if best and second and abs(best.confidence - second.confidence) < 0.075:
            best.confidence = round(best.confidence - 0.25, 3)
            best.qc_flags.append(
                "Alternate peak pairing nearly as likely - ambiguous call. (-0.25)"
            )

        return best or self.fallback_homozygote(
            marker, peaks, "probabilistic", note="No confident pairing found."
        )


@register_diploid_strategy("strict_stutter")
class StrictStutterCaller(BaseDiploidCaller):
    def call_genotype(
        self,
        peaks: List[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        if not peaks:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[],
                strategy="strict_stutter",
                qc_flags=["No peaks to call."],
            )

        peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)
        major = peaks[0]
        if len(peaks) == 1:
            return self.fallback_homozygote(marker, peaks, "strict_stutter")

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
                strategy="strict_stutter",
                qc_flags=[
                    f"Minor peak ({minor.position:.1f}) may be stutter; homozygous call."
                ],
            )

        return GenotypeResult(
            marker=marker.marker,
            alleles=sorted([round(major.position), round(minor.position)]),
            confidence=0.80,
            strategy="strict_stutter",
            qc_flags=[f"Minor peak included (ratio = {ratio:.2f})."],
        )


@register_diploid_strategy("lenient_ratio")
class LenientRatioCaller(BaseDiploidCaller):
    def call_genotype(
        self,
        peaks: List[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        if not peaks:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[],
                strategy="lenient_ratio",
                qc_flags=["No peaks to call."],
            )

        peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)
        major = peaks[0]
        if len(peaks) == 1:
            return self.fallback_homozygote(marker, peaks, "lenient_ratio")

        minor = peaks[1]
        ratio = minor.intensity / major.intensity
        threshold = config.relative_peak_threshold

        if ratio >= threshold:
            return GenotypeResult(
                marker=marker.marker,
                alleles=sorted([round(major.position), round(minor.position)]),
                confidence=0.85,
                strategy="lenient_ratio",
                qc_flags=[f"Calling heterozygote (ratio = {ratio:.2f})."],
            )
        else:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[round(major.position)] * 2,
                confidence=0.80,
                strategy="lenient_ratio",
                qc_flags=[
                    f"Minor peak below threshold (ratio = {ratio:.2f}); homozygous call."
                ],
            )


@register_diploid_strategy("haploid")
class HaploidCaller(BaseDiploidCaller):
    def call_genotype(
        self,
        peaks: List[Peak],
        marker: MarkerConfig,
        config: GlobalConfig,
        max_liz_intensity: float = 0.0,
    ) -> GenotypeResult:
        if not peaks:
            return GenotypeResult(
                marker=marker.marker,
                alleles=[],
                strategy="haploid",
                qc_flags=["No peaks to call."],
            )

        major = max(peaks, key=lambda p: p.intensity)
        return GenotypeResult(
            marker=marker.marker,
            alleles=[round(major.position)],
            confidence=1.0,
            strategy="haploid",
            qc_flags=["Haploid call from major peak."],
        )

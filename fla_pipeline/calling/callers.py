"""Turn one marker's peaks into a genotype."""

from fla_pipeline.calling.evaluator import (
    MOST_CONFIDENT,
    judge_pair,
    stutter_confidence,
    stutter_parent,
)
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import TOO_MANY, GenotypeResult
from fla_pipeline.models.peak import Peak

DIPLOID, HAPLOID = "probabilistic", "haploid"  # the `strategy` in saved projects


def call_genotype(
    peaks: list[Peak],
    marker: MarkerConfig,
    ploidy: int = 2,
    max_liz_intensity: float = 0.0,
) -> GenotypeResult:
    if not peaks:
        strategy = HAPLOID if ploidy == 1 else DIPLOID
        return GenotypeResult.no_call(marker.marker, strategy, "No peaks to call.")
    peaks = sorted(peaks, key=lambda p: p.intensity, reverse=True)
    if ploidy == 1:
        return GenotypeResult(
            marker=marker.marker,
            alleles=[round(peaks[0].position)],
            strategy=HAPLOID,
            qc_flags=["Haploid call from major peak."],
        )
    return _diploid(peaks, marker, max_liz_intensity)


def _diploid(
    peaks: list[Peak], marker: MarkerConfig, max_liz_intensity: float
) -> GenotypeResult:
    if len(peaks) == 1:
        return _homozygote(peaks[0], marker, ["Only one peak; homozygous call."])

    # Set likely stutter aside before pairing, so it is never called as an allele.
    alleles: list[Peak] = []
    flags: list[str] = []
    confidence = MOST_CONFIDENT
    for peak in peaks:
        parent = stutter_parent(peak, peaks, marker)
        if parent is None:
            alleles.append(peak)
            continue
        share = peak.intensity / parent.intensity
        # What was learned says itself whether a peak is unusual; see doubts.py.
        if not marker.active_stutter:
            confidence = min(confidence, stutter_confidence(share))
        flags.append(
            f"Possible stutter: check the {peak.position:.0f} bp peak "
            f"({share:.0%} of the {parent.position:.0f} bp peak)."
        )

    if len(alleles) > 2:
        result = GenotypeResult.no_call(
            marker.marker,
            DIPLOID,
            f"{len(peaks)} strong peaks, and at least {len(alleles)} of them "
            "are not stutter. A diploid has at most 2 alleles.",
        )
        result.metadata[TOO_MANY] = len(alleles)
        return result
    if len(alleles) == 1:
        flags.append("Called homozygous.")
        return _homozygote(alleles[0], marker, flags, confidence)

    sure, reasons = judge_pair(alleles[0], alleles[1], peaks, marker, max_liz_intensity)
    return GenotypeResult(
        marker=marker.marker,
        alleles=sorted(round(peak.position) for peak in alleles),
        confidence=min(sure, confidence),
        strategy=DIPLOID,
        qc_flags=flags + reasons,
    )


def _homozygote(
    peak: Peak,
    marker: MarkerConfig,
    flags: list[str],
    confidence: float = MOST_CONFIDENT,
) -> GenotypeResult:
    return GenotypeResult(
        marker=marker.marker,
        alleles=[round(peak.position)] * 2,
        confidence=confidence,
        strategy=DIPLOID,
        qc_flags=flags,
    )

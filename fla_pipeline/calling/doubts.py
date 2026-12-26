"""Reasons to have a person check a call, however clear its peaks look.

A wrong call with a high confidence is never seen by anyone. When in doubt, add a
reason here: it sends the call to review and is shown beside the trace.
"""

from collections.abc import Iterable, Iterator

from fla_pipeline.calling.evaluator import expected_stutter
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.core.peak_binner import BinnedPeaks, reading_range
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import SPIKE, Peak, RemovedPeak

# An ignored peak at least this tall, relative to the allele, may be a weak allele.
FAINT_ALLELE = 0.15
# Two alleles of one sample can differ about this much in height.
ALLELE_BALANCE = 0.5


def reasons_to_check(
    genotype: GenotypeResult,
    binned: BinnedPeaks,
    marker: MarkerConfig,
    config: GlobalConfig,
    suppressed: Iterable[RemovedPeak] = (),
) -> Iterator[str]:
    called = [p for p in binned.kept if round(p.position) in genotype.alleles]
    for peak in called:
        if peak.doubt:
            yield f"The {peak.position:.0f} bp peak {peak.doubt}."

    tallest = max((p.intensity for p in called), default=0.0)
    low, high = reading_range(marker, config)
    for size, height, reason in suppressed:
        # A narrow signal in several dyes at once can't be anything but a spike.
        if reason == SPIKE or height < config.relative_peak_threshold * tallest:
            continue
        if low <= size <= high:
            yield f"A peak at {size:.1f} bp was {reason}."

    if not called:
        return
    yield from _unusual_stutter(called, binned, marker)
    if config.ploidy == 1:
        yield from _haploid(called[0], binned, marker, config)
    elif len(set(genotype.alleles)) == 1:
        yield from _homozygous(called[0], binned, marker, config)


def _unusual_stutter(
    called: list[Peak], binned: BinnedPeaks, marker: MarkerConfig
) -> Iterator[str]:
    """Peaks too tall for this marker's stutter, but low for a second allele."""
    peaks = [*binned.kept, *binned.faint]
    for peak in peaks:
        # A third peak can't change a call that has two alleles.
        if len(called) > 1 and peak not in called:
            continue
        expected = expected_stutter(peak, peaks, marker)
        if expected is None or not expected.is_unsure(peak):
            continue
        parent = expected.parent
        share = peak.intensity / parent.intensity
        if share < FAINT_ALLELE:
            continue
        yield (
            f"The {peak.position:.0f} bp peak is {share:.0%} as tall as the "
            f"{parent.position:.0f} bp one. That is a lot for this marker's stutter, "
            f"usually {expected.typical / parent.intensity:.0%}, but little for a "
            "second allele."
        )


def _haploid(
    allele: Peak, binned: BinnedPeaks, marker: MarkerConfig, config: GlobalConfig
) -> Iterator[str]:
    for peak in binned.kept:
        ratio = peak.intensity / allele.intensity
        stutter = _is_stutter_position(peak, allele, marker, binned)
        limit = config.stutter_ratio_threshold
        if expected := expected_stutter(peak, [allele], marker):
            limit = expected.most / allele.intensity
        if peak is not allele and not (stutter and ratio <= limit):
            yield (
                f"This haploid sample has a second peak at {peak.position:.0f} bp "
                f"({ratio:.0%} of the called one)."
            )


def _homozygous(
    allele: Peak, binned: BinnedPeaks, marker: MarkerConfig, config: GlobalConfig
) -> Iterator[str]:
    for peak in binned.faint:
        ratio = peak.intensity / allele.intensity
        if ratio >= FAINT_ALLELE and not _is_stutter_position(
            peak, allele, marker, binned
        ):
            yield (
                f"An ignored peak at {peak.position:.0f} bp ({ratio:.0%} of the called "
                "one) could be a weak second allele."
            )
    if allele.intensity * ALLELE_BALANCE < config.min_peak_height:
        yield (
            f"The only allele is weak ({allele.intensity:,.0f}), so a second one could "
            f"be hidden below the minimum height ({config.min_peak_height:,})."
        )


def _is_stutter_position(
    peak: Peak, allele: Peak, marker: MarkerConfig, binned: BinnedPeaks
) -> bool:
    """One or two repeats shorter, one longer, or the shoulder of the allele."""
    distance = round(peak.position - allele.position)
    repeat = marker.repeat_unit
    if abs(distance) <= 1 or repeat is None:
        return abs(distance) <= 1
    if distance == -2 * repeat:
        # Stutter fades with each repeat, so the first step must be the taller one.
        return any(
            round(p.position - allele.position) == -repeat
            and p.intensity > peak.intensity
            for p in [*binned.kept, *binned.faint]
        )
    return distance in (-repeat, repeat)

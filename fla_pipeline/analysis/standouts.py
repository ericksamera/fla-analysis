"""Alleles far from where a marker's alleles usually are.

They are often something else: a peak of another locus, or a spike. They can also be
real, so a person decides.
"""

from collections import Counter
from collections.abc import Iterable

from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.peak_binner import ON_BIN
from fla_pipeline.models.genotype import GenotypeResult

FAR = 10  # repeats between an allele and the nearest usual one
FAR_BP = 20  # at least this far, for short repeats
RARE = 0.1  # share of all copies; a group with more is not a mistake
FEWEST_COPIES = 20  # with fewer, nothing is usual yet
LONGEST_REPEAT = 10  # bp; microsatellite repeats are 1 to 6
TYPICAL_REPEAT = 4  # used in place of one that can't be right
# Shown on both sides of the usual alleles, by whichever is more.
MARGIN = 4  # repeats
MARGIN_BP = 8
MOST_OF_RANGE = 0.7  # if the usual alleles take up this much, all of it is shown


def likely_repeat(repeat: int | None) -> int:
    """The marker's repeat length, unless it must be a typing mistake."""
    if repeat is None:
        return 1
    return repeat if repeat <= LONGEST_REPEAT else TYPICAL_REPEAT


def usual_range(
    genotypes: Iterable[list[int]], repeat: int | None
) -> tuple[int, int] | None:
    """The shortest and longest of the usual alleles, or None if there are too few."""
    copies = Counter(allele for alleles in genotypes for allele in alleles)
    if copies.total() < FEWEST_COPIES:
        return None
    gap = max(FAR * likely_repeat(repeat), FAR_BP)
    groups: list[list[int]] = []
    for allele in sorted(copies):
        if groups and allele - groups[-1][-1] < gap:
            groups[-1].append(allele)
        else:
            groups.append([allele])
    usual = [
        allele
        for group in groups
        if sum(copies[a] for a in group) >= RARE * copies.total()
        for allele in group
    ]
    return (usual[0], usual[-1]) if usual else None


def doubt_far_alleles(
    marker: MarkerConfig, results: list[GenotypeResult], usual: tuple[int, int] | None
) -> None:
    """Send calls to review that have an allele far from the usual ones."""
    if usual is None or marker.lists_peaks:
        return
    low, high = usual
    others = f"{low}" if low == high else f"{low}–{high}"
    for result in results:
        far = [a for a in dict.fromkeys(result.alleles) if not low <= a <= high]
        if far:
            are = "is" if len(far) == 1 else "are"
            result.add_doubt(
                f"{' and '.join(map(str, far))} {are} far from the usual alleles, "
                f"{others}."
            )


def where_to_look(
    marker: MarkerConfig,
    usual: tuple[int, int] | None,
    low: float,
    high: float,
    alleles: Iterable[int] = (),
) -> list[float] | None:
    """The part of the range with the usual alleles, and with these ones.

    None if that is most of the range anyway.
    """
    if usual is None or marker.lists_peaks:
        return None
    margin = max(MARGIN * likely_repeat(marker.repeat_unit), MARGIN_BP)
    start = max(low, min([usual[0], *alleles]) - margin)
    end = min(high, max([usual[1], *alleles]) + margin)
    if end - start >= MOST_OF_RANGE * (high - low):
        return None
    return [round(start, 2), round(end, 2)]


def settings_problem(marker: MarkerConfig, genotypes: Iterable[list[int]]) -> str:
    """What is wrong with the marker itself, if that puts most of its calls in doubt."""
    problems = []
    repeat = marker.repeat_unit or 1
    if repeat > LONGEST_REPEAT:
        problems.append(
            f"The repeat length is {repeat} bp, but microsatellite repeats are "
            "usually 2 to 6 bp."
        )
    low, high = marker.bins
    copies = Counter(allele for alleles in genotypes for allele in alleles)
    outside = sum(
        count
        for allele, count in copies.items()
        if not low - ON_BIN <= allele <= high + ON_BIN
    )
    if copies.total() >= FEWEST_COPIES and 2 * outside > copies.total():
        most = copies.most_common(1)[0][0]
        problems.append(
            f"Most alleles are outside its range, {low}–{high} bp. The most common "
            f"one is {most}."
        )
    return " ".join(problems)

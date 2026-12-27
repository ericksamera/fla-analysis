"""Samples with the same genotype, and how likely that is by chance.

Few or common alleles are often shared by chance, so a match only counts if none would be
expected among this many samples. The chances follow Waits and others (2001).
"""

from collections.abc import Iterable
from dataclasses import dataclass, field

import numpy as np

from fla_pipeline.models.call import Call

# Matches expected by chance, among all pairs of unrelated samples, for one to count.
EXPECTED = 0.05
MISSING = -1


@dataclass(frozen=True)
class NearMatch:
    """Two samples that differ in one allele of one marker."""

    samples: tuple[str, str]
    marker: str
    genotypes: tuple[list[int], list[int]]


@dataclass(frozen=True)
class Matches:
    same: list[list[str]] = field(default_factory=list)  # groups of sample ids
    near: list[NearMatch] = field(default_factory=list)
    markers: list[str] = field(default_factory=list)
    # That two samples have the same genotype at every marker.
    unrelated: float = 1.0
    siblings: float | None = None  # not known for haploids


def chance_of_match(frequencies: np.ndarray) -> float:
    """That two unrelated diploids have the same genotype at one marker."""
    squares, fourths = (frequencies**2).sum(), (frequencies**4).sum()
    return float(2 * squares**2 - fourths)


def chance_for_siblings(frequencies: np.ndarray) -> float:
    """The same for two diploids with the same parents."""
    squares, fourths = (frequencies**2).sum(), (frequencies**4).sum()
    return float(0.25 + 0.5 * squares + 0.5 * squares**2 - 0.25 * fourths)


def find_matches(calls: Iterable[Call]) -> Matches:
    """Compare every pair of samples at the markers that both have a genotype for."""
    found = [call for call in calls if call.alleles]
    samples = list(dict.fromkeys(call.sample_id for call in found))
    markers = sorted({call.marker for call in found})
    if len(samples) < 2:
        return Matches()
    copies = max(len(call.alleles) for call in found)
    row = {name: i for i, name in enumerate(samples)}
    column = {name: i for i, name in enumerate(markers)}
    genotypes = np.full((len(samples), len(markers), copies), MISSING)
    for call in found:
        genotypes[row[call.sample_id], column[call.marker]] = sorted(call.alleles)

    known = genotypes[:, :, 0] != MISSING
    chances, for_siblings = [], []
    for marker in range(len(markers)):
        _, count = np.unique(genotypes[known[:, marker], marker], return_counts=True)
        shares = count / count.sum()
        diploid = copies == 2
        chances.append(chance_of_match(shares) if diploid else (shares**2).sum())
        for_siblings.append(chance_for_siblings(shares))
    weight = np.log(chances)
    enough = np.log(EXPECTED / (len(samples) * (len(samples) - 1) / 2))

    same: list[list[int]] = []
    placed: set[int] = set()
    near = []
    for first in range(len(samples)):
        both = known[first] & known
        alike = both & (genotypes == genotypes[first]).all(axis=2)
        differ = (both & ~alike).sum(axis=1)
        telling = alike @ weight <= enough  # too many equal markers to be chance
        telling[: first + 1] = False
        if first not in placed:
            group = [first]
            for other in np.flatnonzero(telling & (differ == 0)).tolist():
                # Two samples can each match a third with gaps, but not one another.
                if other not in placed and _all_alike(genotypes[[*group, other]]):
                    group.append(other)
            if len(group) > 1:
                same.append(group)
                placed.update(group)
        for other in np.flatnonzero(telling & (differ == 1)).tolist():
            marker = int(np.flatnonzero(both[other] & ~alike[other])[0])
            pair = genotypes[[first, other], marker]
            if copies == 1 or set(pair[0]) & set(pair[1]):
                near.append(
                    NearMatch(
                        (samples[first], samples[other]),
                        markers[marker],
                        (pair[0].tolist(), pair[1].tolist()),
                    )
                )
    return Matches(
        [[samples[i] for i in group] for group in same],
        near,
        markers,
        float(np.exp(weight.sum())),
        float(np.prod(for_siblings)) if copies == 2 else None,
    )


def _all_alike(genotypes: np.ndarray) -> bool:
    """Whether no two of these samples differ at a marker that both have."""
    highest = genotypes.max(axis=0)
    return bool(((genotypes == highest) | (genotypes == MISSING)).all())

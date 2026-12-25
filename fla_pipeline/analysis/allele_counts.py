"""Genotypes counted by marker and population, which every population statistic uses."""

from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np

from fla_pipeline.models.call import Call


@dataclass(frozen=True)
class AlleleCounts:
    """One marker. Arrays have a row per population and a column per allele."""

    marker: str
    alleles: list[int]
    copies: np.ndarray  # copies of each allele
    samples: np.ndarray  # diploid genotypes; one number per population
    heterozygotes: np.ndarray  # heterozygotes that carry each allele

    @property
    def frequencies(self) -> np.ndarray:
        """Share of each allele. Empty for a population without genotypes."""
        totals = self.copies.sum(axis=1, keepdims=True)
        blank = np.full(self.copies.shape, np.nan)
        return np.divide(self.copies, totals, out=blank, where=totals > 0)


def population_names(calls: list[Call]) -> list[str]:
    return sorted({call.population for call in calls if call.alleles})


def count_alleles(calls: list[Call]) -> list[AlleleCounts]:
    """One entry per marker with genotypes, with populations in `population_names`."""
    populations = population_names(calls)
    by_marker: dict[str, dict[str, list[list[int]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for call in calls:
        if call.alleles:
            by_marker[call.marker][call.population].append(call.alleles)

    result = []
    for marker, found in sorted(by_marker.items()):
        names = sorted({a for group in found.values() for pair in group for a in pair})
        copies, samples, heterozygotes = [], [], []
        for population in populations:
            genotypes = found.get(population, [])
            pairs = [alleles for alleles in genotypes if len(alleles) == 2]
            carried = Counter(a for alleles in genotypes for a in alleles)
            mixed = Counter(a for pair in pairs if pair[0] != pair[1] for a in pair)
            copies.append([carried[name] for name in names])
            samples.append(len(pairs))
            heterozygotes.append([mixed[name] for name in names])
        result.append(
            AlleleCounts(
                marker,
                names,
                np.array(copies, dtype=float),
                np.array(samples, dtype=float),
                np.array(heterozygotes, dtype=float),
            )
        )
    return result

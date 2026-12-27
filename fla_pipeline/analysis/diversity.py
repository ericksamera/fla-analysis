"""How varied each population and each marker is."""

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.special import gammaln

from fla_pipeline.analysis.allele_counts import (
    AlleleCounts,
    count_alleles,
    population_names,
)
from fla_pipeline.models.call import Call


@dataclass(frozen=True)
class Diversity:
    table: pd.DataFrame  # one row per population
    richness_copies: int  # allele copies that allelic richness is worked out for


def heterozygosity(counts: AlleleCounts) -> tuple[np.ndarray, np.ndarray]:
    """Share of heterozygotes found and expected, for each population.

    Expected is Nei's (1987) estimate, which corrects for the number of samples. Both
    are empty for a population with fewer than two genotypes.
    """
    n = np.where(counts.samples > 1, counts.samples, np.nan)
    found = counts.heterozygotes.sum(axis=1) / 2 / n
    same = (counts.frequencies**2).sum(axis=1)
    return found, n / (n - 1) * (1 - same - found / (2 * n))


def fixation(found: np.ndarray, expected: np.ndarray) -> np.ndarray:
    """FIS over markers (rows): how many heterozygotes are missing, as a share."""
    known = ~np.isnan(found) & ~np.isnan(expected)
    total = np.where(known, expected, 0).sum(axis=0)
    missing = total - np.where(known, found, 0).sum(axis=0)
    return np.divide(
        missing, total, out=np.full(np.shape(total), np.nan), where=total > 0
    )


def richness(copies: np.ndarray, size: int) -> float:
    """Alleles expected among `size` copies drawn from a population (rarefaction)."""
    total = copies.sum()
    if size < 1 or total < size:
        return np.nan

    def log_ways(items: np.ndarray) -> np.ndarray:
        return gammaln(items + 1) - gammaln(items - size + 1)

    others = total - copies[copies > 0]
    missed = np.exp(log_ways(others[others >= size]) - log_ways(np.array(total)))
    return float(len(others) - missed.sum())


def _mean(values: np.ndarray) -> np.ndarray:
    """Average over markers (rows), ignoring those that are empty."""
    known = ~np.isnan(values)
    count = known.sum(axis=0)
    total = np.where(known, values, 0).sum(axis=0)
    return np.divide(total, count, out=np.full(total.shape, np.nan), where=count > 0)


def diversity(calls: list[Call]) -> Diversity:
    """Averages over markers for each population."""
    populations = population_names(calls)
    markers = count_alleles(calls)
    if not markers:
        return Diversity(pd.DataFrame(), 0)
    totals = np.array([m.copies.sum(axis=1) for m in markers])
    # Populations are only comparable on the same markers and the same number of copies.
    everywhere = [m for m, copies in zip(markers, totals) if copies.all()]
    size = int(min((m.copies.sum(axis=1).min() for m in everywhere), default=0))
    rarefied = np.array(
        [[richness(row, size) for row in m.copies] for m in everywhere]
    ).reshape(-1, len(populations))
    seen = [m.copies > 0 for m in markers]
    private = sum((s & (s.sum(axis=0) == 1)).sum(axis=1) for s in seen)
    alleles = np.array([s.sum(axis=1) for s in seen], dtype=float)
    found, expected = map(np.array, zip(*map(heterozygosity, markers)))
    samples = pd.Series({c.sample_id: c.population for c in calls if c.alleles})
    table = pd.DataFrame(
        {
            "Samples": samples.value_counts().reindex(populations),
            "Alleles per marker": _mean(np.where(totals > 0, alleles, np.nan)),
            "Allelic richness": _mean(rarefied),
            "Heterozygotes, found": _mean(found),
            "Heterozygotes, expected": _mean(expected),
            "Inbreeding (FIS)": fixation(found, expected),
            "Alleles found only here": private,
        },
        index=populations,
    )
    return Diversity(table, size)

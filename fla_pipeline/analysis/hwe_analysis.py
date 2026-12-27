"""Exact test for Hardy-Weinberg proportions, for any number of alleles.

Every population is tested by itself: samples pooled from populations that differ have
too few heterozygotes even if each population is fine.
"""

from collections import Counter, defaultdict
from dataclasses import dataclass
from math import log
from typing import TypeVar

import numpy as np
from scipy.special import gammaln

from fla_pipeline.models.call import Call

MIN_SAMPLES = 5  # below this, no result would mean anything
SHUFFLES = 10_000
ENOUGH_HITS = 200  # a p-value this well known needs no more shuffles
BATCH = 1_000

Key = TypeVar("Key")


@dataclass(frozen=True)
class HweTest:
    marker: str
    population: str
    samples: int
    p_value: float | None = None  # None without two alleles and enough samples
    corrected: float | None = None  # for the number of tests (Holm)


def hwe_tests(calls: list[Call]) -> list[HweTest]:
    """One test for each marker in each population."""
    groups: dict[tuple[str, str], list[list[int]]] = defaultdict(list)
    for call in calls:
        if len(call.alleles) == 2:
            groups[call.marker, call.population].append(call.alleles)
    # A correction for many tests needs p-values that are known more finely.
    shuffles = max(SHUFFLES, 100 * len(groups))
    found = {key: exact_p(group, shuffles) for key, group in sorted(groups.items())}
    corrected = holm({key: p for key, p in found.items() if p is not None})
    return [
        HweTest(*key, len(groups[key]), p, corrected.get(key))
        for key, p in found.items()
    ]


def exact_p(genotypes: list[list[int]], shuffles: int = SHUFFLES) -> float | None:
    """How often chance gives genotypes at least as unlikely as these.

    With the allele counts fixed, all genotypes are listed for two alleles. For more,
    the alleles are shuffled among samples (Guo and Thompson, 1992).
    """
    names = sorted({a for pair in genotypes for a in pair})
    if len(genotypes) < MIN_SAMPLES or len(names) < 2:
        return None
    if len(names) == 2:
        return _two_alleles(Counter(tuple(sorted(pair)) for pair in genotypes))

    codes = np.searchsorted(names, np.array(genotypes))
    observed = _log_chance(codes[None], len(names))[0]
    copies = codes.ravel()
    random = np.random.default_rng(0)  # the same data always gives the same answer
    hits = done = 0
    while done < shuffles and hits < ENOUGH_HITS:
        shuffled = random.permuted(np.tile(copies, (BATCH, 1)), axis=1)
        chances = _log_chance(shuffled.reshape(BATCH, -1, 2), len(names))
        hits += int(np.sum(chances <= observed + 1e-9))
        done += BATCH
    return (hits + 1) / (done + 1)


def _log_chance(genotypes: np.ndarray, alleles: int) -> np.ndarray:
    """Log probability of each set of genotypes (rows), up to a constant."""
    low, high = genotypes.min(axis=2), genotypes.max(axis=2)
    rows = np.arange(len(genotypes))[:, None]
    pairs = alleles * alleles
    counts = np.bincount(
        (rows * pairs + low * alleles + high).ravel(), minlength=len(rows) * pairs
    ).reshape(-1, pairs)
    return np.sum(low != high, axis=1) * log(2) - gammaln(counts + 1).sum(axis=1)


def _two_alleles(counts: Counter) -> float:
    rare, common = sorted(
        Counter(a for pair in counts.elements() for a in pair).values()
    )
    mixed = np.arange(rare % 2, rare + 1, 2)  # possible numbers of heterozygotes
    chances = (
        mixed * log(2)
        - gammaln(mixed + 1)
        - gammaln((rare - mixed) / 2 + 1)
        - gammaln((common - mixed) / 2 + 1)
    )
    chances = np.exp(chances - chances.max())
    found = sum(n for (a, b), n in counts.items() if a != b)
    limit = chances[mixed == found][0] * (1 + 1e-9)
    return float(chances[chances <= limit].sum() / chances.sum())


def holm(p_values: dict[Key, float]) -> dict[Key, float]:
    """Correct p-values for how many there are (Holm, 1979)."""
    corrected, highest = {}, 0.0
    ordered = sorted(p_values.items(), key=lambda item: item[1])
    for done, (key, p) in enumerate(ordered):
        highest = max(highest, min(1.0, p * (len(ordered) - done)))
        corrected[key] = highest
    return corrected

"""FST between populations, corrected for the number of samples.

Weir and Cockerham (1984). Slightly negative values are normal and mean no difference.
"""

import numpy as np

from fla_pipeline.analysis.allele_counts import AlleleCounts


def fst_parts(counts: AlleleCounts, rows: list[int] | None = None) -> tuple[float, ...]:
    """Variance between populations and in all, which add up over markers.

    `rows` picks populations. Both are empty if fewer than two of them have genotypes.
    """
    chosen = np.arange(len(counts.samples)) if rows is None else np.array(rows)
    chosen = chosen[counts.samples[chosen] > 0]
    n = counts.samples[chosen]
    r = len(chosen)
    if r < 2 or n.mean() <= 1:
        return np.nan, np.nan
    p = counts.frequencies[chosen]
    h = counts.heterozygotes[chosen] / n[:, None]
    mean, total = n.mean(), n.sum()
    size = (total - (n**2).sum() / total) / (r - 1)
    average = n @ p / total
    spread = n @ (p - average) ** 2 / ((r - 1) * mean)
    mixed = n @ h / total
    within = average * (1 - average) - (r - 1) / r * spread
    between = mean / size * (spread - (within - mixed / 4) / (mean - 1))
    samples = (
        mean / (mean - 1) * (within - (2 * mean - 1) / (4 * mean) * mixed)
    )  # between samples in a population
    return float(between.sum()), float((between + samples + mixed / 2).sum())


def fst(markers: list[AlleleCounts]) -> float | None:
    """FST over these markers, or None if it can't be measured."""
    between, total = np.nansum([(0.0, 0.0), *map(fst_parts, markers)], axis=0)
    return float(between / total) if total > 0 else None

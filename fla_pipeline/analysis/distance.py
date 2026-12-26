"""Genetic distance between samples, and between populations.

Each marker's share in a distance is kept apart, so that a tree can be tested by
resampling the markers.
"""

import itertools
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

from fla_pipeline.analysis.allele_counts import (
    AlleleCounts,
    count_alleles,
    population_names,
)
from fla_pipeline.analysis.fst_analysis import fst_parts
from fla_pipeline.config import DistanceConfig, MarkerConfig
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult


@dataclass(frozen=True)
class Distances:
    names: list[str]  # sample ids or populations
    markers: list[str]  # the ones used
    # Distances if each marker counts this many times. A pair is empty or infinite if
    # it can't be compared.
    weighted: Callable[[np.ndarray], np.ndarray]
    left_out: list[str] = field(default_factory=list)  # with too few markers

    @property
    def matrix(self) -> pd.DataFrame:
        values = self.weighted(np.ones(len(self.markers)))
        return pd.DataFrame(values, index=self.names, columns=self.names)


# --- Between samples ---


def bruvo(first: list[int], second: list[int], repeat: float) -> float:
    """How many repeats apart two genotypes are, from 0 to 1 (Bruvo and others, 2004).

    If one has fewer alleles, its own are repeated in the way that fits best.
    """
    few, many = sorted((first, second), key=len)
    best = np.inf
    for extra in itertools.combinations_with_replacement(few, len(many) - len(few)):
        steps = np.abs(np.subtract.outer([*few, *extra], many)) / repeat
        costs = 1 - 2.0**-steps  # not rounded: alleles can sit between whole repeats
        best = min(best, float(costs[linear_sum_assignment(costs)].mean()))
    return best


def shared_alleles(first: list[int], second: list[int], repeat: float = 1) -> float:
    """1 minus the share of alleles in common (Bowcock and others, 1994)."""
    in_common = (Counter(first) & Counter(second)).total()
    return 1 - in_common / max(len(first), len(second))


SAMPLE_METRICS: dict[str, Callable[[list[int], list[int], float], float]] = {
    "bruvo": bruvo,
    "shared_alleles": shared_alleles,
}


def sample_distances(
    calls: list[Call],
    markers: list[MarkerConfig],
    config: DistanceConfig,
    min_share: float = 0,
) -> Distances:
    """Distances averaged over markers, between samples with any usable genotype.

    Samples without a marker in common are placed at the largest distance, 1. Those with
    less than `min_share` of the markers are left out.
    """
    usable = [call for call in calls if is_usable(call.result, config)]
    needed = config.min_sample_count
    genotyped = Counter(call.marker for call in usable)
    counted = {m.marker for m in markers if genotyped[m.marker] >= max(1, needed)}
    per_sample = Counter(call.sample_id for call in usable if call.marker in counted)
    left_out = sorted(
        {
            call.sample_id
            for call in usable
            if per_sample[call.sample_id] < min_share * len(counted)
        }
    )
    usable = [call for call in usable if call.sample_id not in left_out]
    samples = sorted({call.sample_id for call in usable})
    place = {sample: i for i, sample in enumerate(samples)}
    metric = SAMPLE_METRICS[config.metric]
    names, values, known = [], [], []
    for marker in sorted(markers, key=lambda m: m.marker):
        found = {place[c.sample_id]: c for c in usable if c.marker == marker.marker}
        if len(found) < max(1, needed):
            continue
        # Many samples share a genotype, so each distinct pair is compared once.
        genotypes = sorted({tuple(sorted(call.alleles)) for call in found.values()})
        number = {genotype: i for i, genotype in enumerate(genotypes)}
        between = np.zeros((len(genotypes), len(genotypes)))
        for i, j in itertools.combinations(range(len(genotypes)), 2):
            pair = list(genotypes[i]), list(genotypes[j])
            between[i, j] = between[j, i] = metric(*pair, marker.repeat_unit or 1)
        rows = np.array(list(found))
        which = [number[tuple(sorted(call.alleles))] for call in found.values()]
        value = np.zeros((len(samples), len(samples)), dtype=np.float32)
        has = np.zeros(len(samples), dtype=np.float32)
        value[np.ix_(rows, rows)] = between[np.ix_(which, which)]
        has[rows] = 1
        names.append(marker.marker)
        values.append(value)
        known.append(has)

    n = len(samples)
    parts = np.array(values, dtype=np.float32).reshape(-1, n, n)
    present = np.array(known, dtype=np.float32).reshape(-1, n)

    def weighted(weights: np.ndarray) -> np.ndarray:
        total = np.tensordot(weights.astype(np.float32), parts, axes=1)
        count = (present.T * weights.astype(np.float32)) @ present
        mean = np.divide(total, count, out=np.ones((n, n)), where=count > 0)
        np.fill_diagonal(mean, 0)
        return mean

    return Distances(samples, names, weighted, left_out)


# --- Between populations ---


def _average(weights: np.ndarray, parts: np.ndarray) -> np.ndarray:
    """Weighted sum over markers. A pair without a marker in common is empty."""
    known = ~np.isnan(parts)
    total = np.tensordot(weights, np.where(known, parts, 0), axes=1)
    return np.where(np.tensordot(weights, known, axes=1) > 0, total, np.nan)


def _nei_1983(markers: list[AlleleCounts]) -> Callable[[np.ndarray], np.ndarray]:
    roots = [np.sqrt(marker.frequencies) for marker in markers]
    shared = np.array([root @ root.T for root in roots])
    counted = np.where(np.isnan(shared), np.nan, 1.0)
    return lambda w: np.maximum(0, 1 - _average(w, shared) / _average(w, counted))


def _nei_1972(markers: list[AlleleCounts]) -> Callable[[np.ndarray], np.ndarray]:
    both = np.array([m.frequencies @ m.frequencies.T for m in markers])
    own = np.diagonal(both, axis1=1, axis2=2)
    # Only markers that both populations have.
    first = np.where(np.isnan(both), np.nan, own[:, :, None])

    def weighted(weights: np.ndarray) -> np.ndarray:
        sizes = _average(weights, first)
        with np.errstate(divide="ignore"):  # no allele in common is infinitely far
            distance = -np.log(_average(weights, both) / np.sqrt(sizes * sizes.T))
        return np.maximum(0, distance)

    return weighted


def _fst(markers: list[AlleleCounts]) -> Callable[[np.ndarray], np.ndarray]:
    count = len(markers[0].samples)
    parts = np.full((2, len(markers), count, count), np.nan)
    for i, j in itertools.combinations(range(count), 2):
        for k, marker in enumerate(markers):
            parts[:, k, i, j] = parts[:, k, j, i] = fst_parts(marker, [i, j])

    def weighted(weights: np.ndarray) -> np.ndarray:
        between, total = _average(weights, parts[0]), _average(weights, parts[1])
        blank = np.full(total.shape, np.nan)
        result = np.divide(between, total, out=blank, where=total > 0)
        np.fill_diagonal(result, 0)
        return np.maximum(0, result)  # below zero means no difference

    return weighted


POPULATION_METRICS = {"nei_1983": _nei_1983, "nei_1972": _nei_1972, "fst": _fst}


def population_distances(calls: list[Call], metric: str) -> Distances:
    markers = count_alleles(calls)
    if not markers:
        return Distances([], [], lambda weights: np.zeros((0, 0)))
    return Distances(
        population_names(calls),
        [marker.marker for marker in markers],
        POPULATION_METRICS[metric](markers),
    )


def is_usable(result: GenotypeResult, config: DistanceConfig) -> bool:
    """Whether a call counts in any statistic or export."""
    return bool(result.alleles) and result.confidence >= config.min_confidence


def perform_pcoa(
    distance_matrix: pd.DataFrame, n_components: int = 2
) -> tuple[np.ndarray, np.ndarray]:
    """Coordinates, and the share of the variation that each axis shows.

    Genetic distances rarely fit in any space exactly, which gives some axes a negative
    share. Those are left out of the total, so the shares never add up to more than 1.
    """
    D = distance_matrix.values.astype(float)
    n = D.shape[0]

    if n_components < 1:
        raise ValueError("n_components must be at least 1")
    if n < n_components:
        raise ValueError(f"Not enough samples for {n_components} components")

    D2 = D**2
    J = np.eye(n) - np.ones((n, n)) / n
    B = -0.5 * J @ D2 @ J
    eigvals, eigvecs = np.linalg.eigh(B)
    idx = np.argsort(eigvals)[::-1]
    eigvals = eigvals[idx]
    eigvecs = eigvecs[:, idx]
    pos_idx = eigvals > 0
    positive_values = eigvals[pos_idx]
    positive_coords = eigvecs[:, pos_idx] * np.sqrt(positive_values)
    # Identical genotypes and low-rank matrices may have fewer positive axes
    # than requested. Keep the return shape stable for the plotting code.
    axis_count = min(n_components, len(positive_values))
    coords = np.zeros((n, n_components))
    coords[:, :axis_count] = positive_coords[:, :axis_count]
    explained = np.zeros(n_components)
    total = positive_values.sum()
    if total > 0:
        explained[:axis_count] = positive_values[:axis_count] / total

    return coords, explained

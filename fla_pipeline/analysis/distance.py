from dataclasses import dataclass

import numpy as np
import pandas as pd

from fla_pipeline.analysis.metrics.base import BaseDistanceMetric
from fla_pipeline.analysis.metrics.bruvo import BruvoDistanceMetric
from fla_pipeline.analysis.metrics.nei import NeiDistanceMetric
from fla_pipeline.config import DistanceConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult

# Metric registry
DISTANCE_REGISTRY: dict[str, type[BaseDistanceMetric]] = {
    "bruvo": BruvoDistanceMetric,
    "nei": NeiDistanceMetric,
    # etc.
}


@dataclass(frozen=True)
class DistanceResult:
    matrix: pd.DataFrame
    included_markers: list[str]
    log: list[str]  # filled only in debug mode


def compute_distances(
    genotypes: dict[str, dict[str, GenotypeResult]],
    markers: dict[str, MarkerConfig],
    config: DistanceConfig,
) -> DistanceResult:
    """Average distance between samples. `genotypes` is sample -> marker -> call."""
    samples = sorted(genotypes)
    metric_cls = DISTANCE_REGISTRY.get(config.metric)
    if not metric_cls:
        raise ValueError(f"Unknown distance metric: {config.metric}")
    metric: BaseDistanceMetric = metric_cls(debug=config.debug_mode)

    # Filter once per marker, not once per pair of samples.
    usable: dict[str, dict[str, GenotypeResult]] = {}
    for marker in sorted(markers):
        calls = {
            sample: results[marker]
            for sample, results in genotypes.items()
            if marker in results and is_usable(results[marker], config)
        }
        enough = (
            not config.marker_exclusion_enabled or len(calls) >= config.min_sample_count
        )
        if calls and enough:
            usable[marker] = calls

    n = len(samples)
    totals = np.zeros((n, n))
    counts = np.zeros((n, n))
    # Many samples share a genotype, so each distinct pair is computed once.
    cache: dict[tuple, float | None] = {}
    for marker, calls in usable.items():
        marker_cfg = markers[marker]
        cache.clear()
        present = [(i, calls[s]) for i, s in enumerate(samples) if s in calls]
        for position, (i, geno1) in enumerate(present):
            for j, geno2 in present[position:]:
                pair = (tuple(geno1.alleles), tuple(geno2.alleles))
                # Debug logs should list every comparison.
                if config.debug_mode or pair not in cache:
                    cache[pair] = metric.compute(geno1, geno2, marker_cfg)
                value = cache[pair]
                if value is not None:
                    totals[i, j] += value
                    counts[i, j] += 1

    # Pairs with nothing to compare are placed at the maximum distance.
    upper = np.divide(totals, counts, out=np.ones((n, n)), where=counts > 0)
    matrix = np.triu(upper, 1)
    matrix = matrix + matrix.T

    return DistanceResult(
        matrix=pd.DataFrame(matrix, index=samples, columns=samples),
        included_markers=list(usable),
        log=metric.get_logs(),
    )


def is_usable(result: GenotypeResult, config: DistanceConfig) -> bool:
    """Whether a call counts in any statistic or export."""
    return bool(result.alleles) and (
        not config.confidence_filter_enabled
        or result.confidence >= config.min_confidence
    )


def perform_pcoa(
    distance_matrix: pd.DataFrame, n_components: int = 2
) -> tuple[np.ndarray, np.ndarray]:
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
    total = eigvals.sum()
    if total > 0:
        explained[:axis_count] = positive_values[:axis_count] / total

    return coords, explained

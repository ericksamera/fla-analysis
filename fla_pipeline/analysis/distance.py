from typing import Any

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


class DistanceCalculator:
    def __init__(
        self,
        genotype_matrix: dict[str, dict[str, GenotypeResult]],
        marker_configs: dict[str, MarkerConfig],
        sample_metadata: dict[str, dict[str, Any]] | None = None,
    ) -> None:
        self.genotypes = genotype_matrix  # sample -> marker -> GenotypeResult
        self.marker_configs = marker_configs
        self.metadata = sample_metadata or {}
        self.samples = sorted(genotype_matrix.keys())
        self.debug_logs: list[str] = []
        self.included_markers: list[str] = []

    def compute_matrix(self, config: DistanceConfig) -> pd.DataFrame:
        metric_cls = DISTANCE_REGISTRY.get(config.metric)
        if not metric_cls:
            raise ValueError(f"Unknown distance metric: {config.metric}")
        metric: BaseDistanceMetric = metric_cls(debug=config.debug_mode)

        # Filter once per marker, not once per pair of samples.
        usable: dict[str, dict[str, GenotypeResult]] = {}
        for marker in sorted(self.marker_configs):
            calls = {
                sample: results[marker]
                for sample, results in self.genotypes.items()
                if marker in results and self._is_usable(results[marker], config)
            }
            enough = (
                not config.marker_exclusion_enabled
                or len(calls) >= config.min_sample_count
            )
            if calls and enough:
                usable[marker] = calls
        self.included_markers = list(usable)

        n = len(self.samples)
        totals = np.zeros((n, n))
        counts = np.zeros((n, n))
        # Many samples share a genotype, so each distinct pair is computed once.
        cache: dict[tuple, float | None] = {}
        for marker, calls in usable.items():
            marker_cfg = self.marker_configs[marker]
            cache.clear()
            present = [(i, calls[s]) for i, s in enumerate(self.samples) if s in calls]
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

        self.debug_logs = metric.get_logs()
        return pd.DataFrame(matrix, index=self.samples, columns=self.samples)

    @staticmethod
    def _is_usable(result: GenotypeResult, config: DistanceConfig) -> bool:
        return bool(result.alleles) and (
            not config.confidence_filter_enabled
            or result.confidence >= config.min_confidence
        )

    def perform_pcoa(
        self, distance_matrix: pd.DataFrame, n_components: int = 2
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

    def get_debug_log(self) -> str:
        return "\n".join(self.debug_logs)

    def get_included_markers(self) -> list[str]:
        return self.included_markers

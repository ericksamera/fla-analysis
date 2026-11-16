# fla_pipeline/analysis/distance.py

from fla_pipeline.analysis.config import DistanceConfig
from fla_pipeline.analysis.metrics.nei import NeiDistanceMetric
from fla_pipeline.analysis.metrics.bruvo import BruvoDistanceMetric
from fla_pipeline.analysis.metrics.base import BaseDistanceMetric
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.config.marker_config import MarkerConfig
from typing import Any, Dict, List, Optional
import pandas as pd
import numpy as np

# Metric registry
DISTANCE_REGISTRY: dict[str, type[BaseDistanceMetric]] = {
    "bruvo": BruvoDistanceMetric,
    "nei": NeiDistanceMetric,
    # etc.
}


class DistanceCalculator:
    def __init__(
        self,
        genotype_matrix: Dict[str, Dict[str, GenotypeResult]],
        marker_configs: Dict[str, MarkerConfig],
        sample_metadata: Optional[Dict[str, Dict[str, Any]]] = None,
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

        dist_matrix = pd.DataFrame(np.nan, index=self.samples, columns=self.samples)
        self.included_markers.clear()

        for i, s1 in enumerate(self.samples):
            for j, s2 in enumerate(self.samples):
                if j < i:
                    continue

                markers = self._shared_markers(s1, s2, config)

                if not markers:
                    dist_matrix.at[s1, s2] = 1.0
                    dist_matrix.at[s2, s1] = 1.0
                    continue

                distances = []
                for marker in markers:
                    geno1 = self.genotypes[s1].get(marker)
                    geno2 = self.genotypes[s2].get(marker)
                    marker_cfg = self.marker_configs.get(marker)
                    if geno1 is None or geno2 is None or marker_cfg is None:
                        continue

                    result = metric.compute(geno1, geno2, marker_cfg)
                    if result is not None:
                        distances.append(result)

                avg = sum(distances) / len(distances) if distances else 1.0
                dist_matrix.at[s1, s2] = avg
                dist_matrix.at[s2, s1] = avg

        self.debug_logs = metric.get_logs()
        return dist_matrix

    def _shared_markers(self, s1: str, s2: str, config: DistanceConfig) -> List[str]:
        g1 = self.genotypes[s1]
        g2 = self.genotypes[s2]

        markers = set(g1) & set(g2) & set(self.marker_configs)
        filtered: list[str] = []

        for marker in sorted(markers):
            geno1 = g1.get(marker)
            geno2 = g2.get(marker)

            if not geno1 or not geno2:
                continue
            if config.confidence_filter_enabled and (
                geno1.confidence < config.min_confidence
                or geno2.confidence < config.min_confidence
            ):
                continue

            if config.marker_exclusion_enabled:
                sample_count = sum(
                    1
                    for g in self.genotypes.values()
                    if marker in g
                    and (
                        not config.confidence_filter_enabled
                        or g[marker].confidence >= config.min_confidence
                    )
                )
                if sample_count < config.min_sample_count:
                    continue

            filtered.append(marker)

        # Save for UI preview
        preview_sample = self.samples[1] if len(self.samples) > 1 else self.samples[0]
        if s1 == self.samples[0] and s2 == preview_sample:  # only once
            self.included_markers = filtered

        return filtered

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

    def get_included_markers(self) -> List[str]:
        return self.included_markers

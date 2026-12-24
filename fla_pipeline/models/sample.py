from dataclasses import dataclass, field
from typing import Any
from uuid import uuid4

import numpy as np

from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak


def _to_json_list(values: np.ndarray) -> list:
    """Whole numbers (raw intensities) are written as ints to keep files small."""
    whole = values.astype(np.int64) if np.isfinite(values).all() else None
    if whole is not None and np.array_equal(whole, values):
        return whole.tolist()
    return values.tolist()


@dataclass
class Sample:
    sample_id: str
    file_path: str
    sample_uid: str = field(default_factory=lambda: str(uuid4()))
    fsa_data: dict[str, Any] | None = None
    peaks: dict[str, list[Peak]] | None = None
    suppressed_peaks: dict[str, list[tuple[float, float]]] | None = field(
        default_factory=dict
    )
    marker_results: dict[str, GenotypeResult] | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "sample_id": self.sample_id,
            "file_path": self.file_path,
            "sample_uid": self.sample_uid,
            "metadata": self.metadata,
            "fsa_data": (
                {
                    "name": self.fsa_data.get("name"),
                    "smap": self.fsa_data["smap"].tolist(),
                    "channels": {
                        k: _to_json_list(v)
                        for k, v in self.fsa_data["channels"].items()
                    },
                }
                if self.fsa_data
                else None
            ),
            "peaks": (
                {k: [p.to_dict() for p in v] for k, v in self.peaks.items()}
                if self.peaks is not None
                else None
            ),
            "suppressed_peaks": self.suppressed_peaks or {},
            "marker_results": (
                {k: v.to_dict() for k, v in self.marker_results.items()}
                if self.marker_results is not None
                else None
            ),
        }

    @property
    def name(self) -> str:
        return str(self.metadata.get("Sample Name", self.sample_id))

    @property
    def population(self) -> str:
        return str(self.metadata.get("Population", "Unknown"))

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "Sample":
        if data.get("_type") == "Sample":
            data = data["data"]
        sample = Sample(
            sample_id=data["sample_id"],
            file_path=data["file_path"],
            sample_uid=data.get("sample_uid", str(uuid4())),
            metadata=data.get("metadata", {}),
            suppressed_peaks={
                channel: [
                    (float(position), float(intensity)) for position, intensity in peaks
                ]
                for channel, peaks in (data.get("suppressed_peaks") or {}).items()
            },
        )

        if "fsa_data" in data and data["fsa_data"]:
            sample.fsa_data = {
                "name": data["fsa_data"].get("name", sample.sample_id),
                "smap": np.array(data["fsa_data"]["smap"], dtype=float),
                "channels": {
                    k: np.array(v, dtype=float)
                    for k, v in data["fsa_data"]["channels"].items()
                },
            }

        if data.get("peaks") is not None:
            sample.peaks = {
                k: [Peak.from_dict(p) for p in v] for k, v in data["peaks"].items()
            }

        if data.get("marker_results") is not None:
            sample.marker_results = {
                k: GenotypeResult.from_dict(v) if isinstance(v, dict) else v
                for k, v in data["marker_results"].items()
            }

        return sample

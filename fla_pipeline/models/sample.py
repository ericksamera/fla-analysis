from dataclasses import dataclass, field
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.genotype import GenotypeResult
from typing import Optional, Dict, Any
import numpy as np
from uuid import uuid4


@dataclass
class Sample:
    sample_id: str
    file_path: str
    sample_uid: str = field(default_factory=lambda: str(uuid4()))
    fsa_data: Optional[Dict[str, Any]] = None
    peaks: Optional[Dict[str, list[Peak]]] = None
    suppressed_peaks: Optional[Dict[str, list[tuple[float, float]]]] = field(
        default_factory=dict
    )
    marker_results: Optional[Dict[str, GenotypeResult]] = None
    metadata: Dict[str, Any] = field(default_factory=dict)
    run_metrics: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "sample_id": self.sample_id,
            "file_path": self.file_path,
            "sample_uid": self.sample_uid,
            "metadata": self.metadata,
            "run_metrics": self.run_metrics,
            "fsa_data": (
                {
                    "name": self.fsa_data.get("name"),
                    "smap": self.fsa_data["smap"].tolist(),
                    "channels": {
                        k: v.tolist() for k, v in self.fsa_data["channels"].items()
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

    @staticmethod
    def from_dict(data: Dict[str, Any]) -> "Sample":
        if data.get("_type") == "Sample":
            data = data["data"]
        sample = Sample(
            sample_id=data["sample_id"],
            file_path=data["file_path"],
            sample_uid=data.get("sample_uid", str(uuid4())),
            metadata=data.get("metadata", {}),
            run_metrics=data.get("run_metrics", {}),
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

    @property
    def dict(self) -> Dict[str, Any]:
        return self.to_dict()

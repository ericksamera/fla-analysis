from dataclasses import dataclass, field
from typing import Any
from uuid import uuid4

from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.trace import Trace


@dataclass
class Sample:
    sample_id: str
    file_path: str
    sample_uid: str = field(default_factory=lambda: str(uuid4()))
    trace: Trace | None = None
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
            "fsa_data": self.trace.to_dict() if self.trace else None,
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

        if data.get("fsa_data"):
            sample.trace = Trace.from_dict(data["fsa_data"], sample.sample_id)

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

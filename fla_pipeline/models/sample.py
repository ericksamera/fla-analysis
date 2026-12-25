from collections import Counter
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any
from uuid import uuid4

from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak, RemovedPeak
from fla_pipeline.models.trace import Trace

SAMPLE, CONTROL, BLANK = KINDS = ("Sample", "Control", "Blank")
UNKNOWN = "Unknown"  # population


@dataclass
class Sample:
    sample_id: str
    file_path: str
    sample_uid: str = field(default_factory=lambda: str(uuid4()))
    trace: Trace | None = None
    peaks: dict[str, list[Peak]] | None = None
    suppressed_peaks: dict[str, list[RemovedPeak]] | None = field(default_factory=dict)
    marker_results: dict[str, GenotypeResult] | None = None
    metadata: dict[str, Any] = field(default_factory=dict)
    kind: str = SAMPLE
    pool: str = ""  # which set of markers was in the tube, if there are several
    repeat_of: str = ""  # the sample_id of the first run of the same sample
    expected: dict[str, list[int]] = field(default_factory=dict)  # of a control

    def to_dict(self, signals: bool = True) -> dict[str, Any]:
        return {
            "sample_id": self.sample_id,
            "file_path": self.file_path,
            "sample_uid": self.sample_uid,
            "metadata": self.metadata,
            "kind": self.kind,
            "pool": self.pool,
            "repeat_of": self.repeat_of,
            "expected": self.expected,
            "fsa_data": self.trace.to_dict(signals) if self.trace else None,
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
        return str(self.metadata.get("Population", UNKNOWN))

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "Sample":
        if data.get("_type") == "Sample":
            data = data["data"]
        sample = Sample(
            sample_id=data["sample_id"],
            file_path=data["file_path"],
            sample_uid=data.get("sample_uid", str(uuid4())),
            metadata=data.get("metadata", {}),
            kind=data["kind"] if data.get("kind") in KINDS else SAMPLE,
            pool=str(data.get("pool") or ""),
            repeat_of=str(data.get("repeat_of") or ""),
            expected=dict(data.get("expected") or {}),
            suppressed_peaks={
                channel: [RemovedPeak(*peak) for peak in peaks]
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


def sample_labels(samples: Mapping[str, Sample]) -> dict[str, str]:
    """Sample names, with the pool or file added where several are the same."""
    names = Counter(sample.name for sample in samples.values())
    in_pools = Counter((sample.name, sample.pool) for sample in samples.values())
    labels = {}
    for sample_id, sample in samples.items():
        labels[sample_id] = sample.name
        if names[sample.name] > 1:
            alone = sample.pool and in_pools[sample.name, sample.pool] == 1
            labels[sample_id] += f" ({sample.pool if alone else sample_id})"
    return labels

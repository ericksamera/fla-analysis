from dataclasses import dataclass, field
from typing import List, Optional, Dict, Any


@dataclass
class GenotypeResult:
    marker: str
    alleles: List[int]
    confidence: float = 1.0
    is_valid: bool = True
    strategy: Optional[str] = None
    qc_flags: List[str] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> Dict[str, Any]:
        return {
            "marker": self.marker,
            "alleles": self.alleles,
            "confidence": float(self.confidence),
            "is_valid": bool(self.is_valid),
            "strategy": self.strategy,
            "qc_flags": self.qc_flags,
            "metadata": self.metadata,
        }

    @staticmethod
    def from_dict(data: Dict[str, Any]) -> "GenotypeResult":
        if data.get("_type") == "GenotypeResult":
            data = data["data"]
        # Older sessions may store whole-base-pair allele sizes as strings.
        alleles = []
        for allele in data["alleles"]:
            value = int(allele)
            if isinstance(allele, bool) or (
                isinstance(allele, float) and allele != value
            ):
                raise ValueError(f"Allele size must be an integer: {allele!r}")
            alleles.append(value)
        return GenotypeResult(
            marker=data["marker"],
            alleles=alleles,
            confidence=float(data.get("confidence", 1.0)),
            is_valid=bool(data.get("is_valid", True)),
            strategy=data.get("strategy"),
            qc_flags=data.get("qc_flags", []),
            metadata=data.get("metadata", {}),
        )

    @property
    def dict(self) -> Dict[str, Any]:
        return self.to_dict()

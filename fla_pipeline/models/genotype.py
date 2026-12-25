from dataclasses import dataclass, field
from typing import Any

# Confidence of a call that has a specific reason to be checked. It is below the
# default review threshold, however clear the peaks look.
DOUBTFUL = 0.6
# In `metadata`: how many peaks could be alleles, if that is more than possible.
TOO_MANY = "too_many_peaks"
BLANK_IS_EMPTY = (
    "blank_is_empty"  # in `metadata`: a blank without peaks, as it should be
)
PEAK_LIST = "peak list"  # the `strategy` of a marker that lists its peaks


@dataclass
class GenotypeResult:
    marker: str
    alleles: list[int]
    confidence: float = 1.0
    is_valid: bool = True
    strategy: str | None = None
    qc_flags: list[str] = field(default_factory=list)
    metadata: dict[str, Any] = field(default_factory=dict)
    # Set once a person has reviewed the call; see fla_pipeline/review.py.
    auto_alleles: list[int] | None = None
    auto_confidence: float | None = None
    review: dict[str, Any] | None = None
    review_history: list[dict[str, Any]] = field(default_factory=list)

    @staticmethod
    def no_call(marker: str, strategy: str, reason: str) -> "GenotypeResult":
        return GenotypeResult(
            marker=marker,
            alleles=[],
            confidence=0.0,
            is_valid=False,
            strategy=strategy,
            qc_flags=[reason],
        )

    def add_doubt(self, reason: str) -> None:
        """Send this call to review, and say why."""
        if reason not in self.qc_flags:
            self.qc_flags.insert(0, reason)
        self.confidence = min(self.confidence, DOUBTFUL)

    def to_dict(self) -> dict[str, Any]:
        return {
            "marker": self.marker,
            "alleles": self.alleles,
            "confidence": float(self.confidence),
            "is_valid": bool(self.is_valid),
            "strategy": self.strategy,
            "qc_flags": self.qc_flags,
            "metadata": self.metadata,
            "auto_alleles": self.auto_alleles,
            "auto_confidence": self.auto_confidence,
            "review": self.review,
            "review_history": self.review_history,
        }

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "GenotypeResult":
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
            # Older sessions stored failed calls with full confidence.
            confidence=float(data.get("confidence", 1.0)) if alleles else 0.0,
            is_valid=bool(alleles) and bool(data.get("is_valid", True)),
            strategy=data.get("strategy"),
            qc_flags=data.get("qc_flags", []),
            metadata=data.get("metadata", {}),
            auto_alleles=data.get("auto_alleles"),
            auto_confidence=data.get("auto_confidence"),
            review=data.get("review"),
            review_history=data.get("review_history") or [],
        )

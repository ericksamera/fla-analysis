from dataclasses import dataclass
from typing import Any


@dataclass
class Peak:
    position: float
    intensity: float
    saturated: bool = False
    note: str = ""
    corrected_intensity: float | None = None
    width: float = 0.0
    doubt: str = ""  # why a person should check a call that uses this peak

    def to_dict(self) -> dict[str, Any]:
        return {
            "position": float(self.position),
            "intensity": float(self.intensity),
            "saturated": bool(self.saturated),
            "note": self.note or "",
            "corrected_intensity": (
                float(self.corrected_intensity)
                if self.corrected_intensity is not None
                else None
            ),
            "width": float(self.width),
            "doubt": self.doubt,
        }

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "Peak":
        return Peak(
            position=float(data["position"]),
            intensity=float(data["intensity"]),
            saturated=bool(data.get("saturated", False)),
            note=str(data.get("note") or ""),
            corrected_intensity=(
                float(data["corrected_intensity"])
                if data.get("corrected_intensity") is not None
                else None
            ),
            width=float(data.get("width", 0.0)),
            doubt=str(data.get("doubt") or ""),
        )

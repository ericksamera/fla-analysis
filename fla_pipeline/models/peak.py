from dataclasses import dataclass
from typing import Any, Dict, Optional


@dataclass
class Peak:
    position: float
    intensity: float
    saturated: bool = False
    note: str = ""
    corrected_intensity: Optional[float] = None
    width: float = 0.0

    def to_dict(self) -> Dict[str, Any]:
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
        }

    @staticmethod
    def from_dict(data: Dict[str, Any]) -> "Peak":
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
        )

    @property
    def dict(self) -> Dict[str, Any]:
        return self.to_dict()

from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import NDArray


def _to_json_list(values: NDArray[np.float64]) -> list:
    """Whole numbers (raw intensities) are written as ints to keep files small."""
    whole = values.astype(np.int64) if np.isfinite(values).all() else None
    if whole is not None and np.array_equal(whole, values):
        return whole.tolist()
    return values.tolist()


@dataclass
class Trace:
    """What was measured: a signal per dye, and the size at each scan."""

    name: str
    smap: NDArray[np.float64]
    channels: dict[str, NDArray[np.float64]]

    @property
    def is_sized(self) -> bool:
        return len(self.smap) > 0

    def to_dict(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "smap": self.smap.tolist(),
            "channels": {k: _to_json_list(v) for k, v in self.channels.items()},
        }

    @staticmethod
    def from_dict(data: dict[str, Any], default_name: str = "") -> "Trace":
        return Trace(
            name=data.get("name", default_name),
            smap=np.array(data["smap"], dtype=float),
            channels={k: np.array(v, dtype=float) for k, v in data["channels"].items()},
        )

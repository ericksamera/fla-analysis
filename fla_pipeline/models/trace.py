from dataclasses import dataclass, field
from typing import Any

import numpy as np
from numpy.typing import NDArray

from fla_pipeline.core.size_standard import Sizing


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
    sizing: Sizing | None = None  # None if it was saved before this was recorded
    well: str = ""  # such as "B1"
    plate: str = ""
    size_shift: float = field(default=0.0, init=False)  # bp added to every size
    measured_sizes: NDArray[np.float64] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        self.measured_sizes = self.smap

    def shift_sizes(self, shift: float) -> None:
        """Move the sizes from where they were measured, not from an earlier shift."""
        measured = self.measured_sizes
        self.size_shift = shift
        # Scans outside the size standard have no size, which is stored as zero.
        self.smap = np.where(measured > 0, measured + shift, measured)

    def resize(self, sizing: Sizing) -> None:
        """Size the trace again, from other labels on its size standard."""
        count = max(map(len, self.channels.values()), default=0)
        self.sizing = sizing
        self.measured_sizes = sizing.sizes_of_scans(count)
        self.shift_sizes(0.0)

    @property
    def is_sized(self) -> bool:
        return len(self.smap) > 0

    @property
    def usable(self) -> NDArray[np.bool_]:
        """Scans with a real size, in ascending order. Ends of a run often have none."""
        size = np.nan_to_num(self.smap, nan=-1.0, posinf=-1.0, neginf=-1.0)
        before = np.maximum.accumulate(np.concatenate(([0.0], size[:-1])))
        return size > before

    def cut(
        self, dye: str, low: float = -np.inf, high: float = np.inf
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Sizes in a range, and one dye's signal there. Both can be empty."""
        signal = self.channels.get(dye)
        if signal is None or len(signal) != len(self.smap):
            return np.zeros(0), np.zeros(0)
        shown = self.usable & (self.smap >= low) & (self.smap <= high)
        return self.smap[shown], np.nan_to_num(signal[shown])

    def signals_to_dict(self) -> dict[str, Any]:
        """The large part, which only changes if the trace is sized again."""
        return {
            "smap": self.measured_sizes.tolist(),
            "channels": {k: _to_json_list(v) for k, v in self.channels.items()},
        }

    def to_dict(self, signals: bool = True) -> dict[str, Any]:
        return {
            "name": self.name,
            "well": self.well,
            "plate": self.plate,
            "size_shift": self.size_shift,
            "sizing": self.sizing.to_dict() if self.sizing else None,
            **(self.signals_to_dict() if signals else {}),
        }

    @staticmethod
    def from_dict(data: dict[str, Any], default_name: str = "") -> "Trace":
        trace = Trace(
            name=data.get("name", default_name),
            smap=np.array(data["smap"], dtype=float),
            channels={k: np.array(v, dtype=float) for k, v in data["channels"].items()},
            sizing=Sizing.from_dict(data["sizing"]) if data.get("sizing") else None,
            well=str(data.get("well") or ""),
            plate=str(data.get("plate") or ""),
        )
        trace.shift_sizes(float(data.get("size_shift", 0.0)))
        return trace

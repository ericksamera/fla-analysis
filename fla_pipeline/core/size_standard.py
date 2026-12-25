"""Turn scans into sizes, using the size standard that ran with every sample.

The standard is DNA of known lengths in its own dye. First its peaks are recognized by
the pattern of gaps between them, then every other scan is placed between those peaks.
"""

import math
from bisect import bisect_left
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass, field
from functools import cached_property
from typing import Any, NamedTuple

import numpy as np
from numpy.typing import NDArray
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.signal import find_peaks, peak_widths

STANDARD_DYE = "LIZ"
GS500 = "GeneScan 500 LIZ"
GS600 = "GeneScan 600 LIZ"
OWN = "Own sizes"
# fmt: off
STANDARDS: dict[str, tuple[int, ...]] = {
    GS600: (
        20, 40, 60, 80, 100, 114, 120, 140, 160, 180, 200, 214, 220, 240, 250, 260, 280,
        300, 314, 320, 340, 360, 380, 400, 414, 420, 440, 460, 480, 500, 514, 520, 540,
        560, 580, 600,
    ),
    GS500: (
        35, 50, 75, 100, 139, 150, 160, 200, 250, 300, 340, 350, 400, 450, 490, 500,
    ),
}
# fmt: on

FEWEST_PEAKS = 4  # fewer can't show whether a match is right
SMALLEST_PEAK = 50.0
SMALLEST_SHARE = 0.1  # of the standard's usual height
SPIKE_WIDTH = 0.5  # of the standard's usual width

# The speed along a run, in scans for each bp, changes little from gap to gap.
SLOWEST, FASTEST = 3.0, 40.0
CHANGE_COST = 15.0  # 10% faster or slower costs 0.15 of a peak
TOO_SUDDEN = 2.0
MOST_SKIPPED = 3  # lengths in a row without a peak
PATHS_KEPT = 3

# A match is good if every peak is where its neighbors say it should be.
MAX_ERROR = 0.75  # bp
MAX_ERROR_OF_GAP = 0.02  # neighbors further apart predict less precisely
MAX_MISSING = 0.1  # of the peaks between the first and the last one found
MANY_UNEXPLAINED = 3  # tall peaks without a length, anywhere in the run
MOST_BLAMED = 5  # wrong labels named at once
MIN_FOUND = 0.6  # of all peaks; a short run misses the longest ones


@dataclass
class Sizing:
    """Which peak of the size standard is which. Make a new one to change a label."""

    standard: str
    sizes: list[int]  # every length in the standard
    scans: dict[int, int] = field(default_factory=dict)  # length -> scan of its peak
    by_hand: bool = False
    unexplained: list[int] = field(default_factory=list)  # scans of other tall peaks

    @property
    def summary(self) -> str:
        text = f"{len(self.scans)} of {len(self.sizes)} standard peaks found"
        if self.errors and not self.problem:
            text += f", at most {max(map(abs, self.errors.values())):.1f} bp off"
        return text

    @property
    def missing(self) -> list[int]:
        """Lengths without a peak, between the first and the last one found."""
        if not self.scans:
            return list(self.sizes)
        low, high = min(self.scans), max(self.scans)
        return [s for s in self.sizes if low < s < high and s not in self.scans]

    @cached_property
    def errors(self) -> dict[int, float]:
        """How far each peak is from where the well-placed ones put it, in bp.

        The first and last peak have no neighbors on one side, so theirs say little.
        """
        return self._errors(self.misplaced)

    @cached_property
    def misplaced(self) -> list[int]:
        """Lengths whose peak is not where it should be, the worst first.

        One wrong label makes its neighbors look wrong too, so the one to blame is the
        one without which the others agree best.
        """
        blamed: list[int] = []
        while (
            len(self.scans) - len(blamed) > FEWEST_PEAKS and len(blamed) < MOST_BLAMED
        ):
            suspects = self._too_far_off(blamed)
            if not suspects:
                return blamed
            lengths = sorted(set(self.scans) - set(blamed))
            places = [lengths.index(s) for s in suspects]
            around = lengths[max(0, min(places) - 1) : max(places) + 2]
            blamed.append(min(around, key=lambda s: self._disagreement([*blamed, s])))
        return blamed

    def _errors(self, leave_out: Sequence[int]) -> dict[int, float]:
        lengths = sorted(set(self.scans) - set(leave_out))
        x = np.array([self.scans[s] for s in lengths], dtype=float)
        y = np.array(lengths, dtype=float)
        if len(lengths) < FEWEST_PEAKS:
            return {}
        errors = {}
        for size in sorted(self.scans)[1:-1]:
            at = bisect_left(lengths, size)
            near = [
                i for i in range(max(0, at - 3), min(len(x), at + 4)) if y[i] != size
            ]
            # Labels in the wrong order can't be on one curve.
            if len(near) < 3 or (np.diff(x[near]) <= 0).any():
                errors[size] = float("inf")
                continue
            curve = CubicSpline(x[near], y[near])
            errors[size] = float(curve(self.scans[size]) - size)
        return errors

    def _too_far_off(self, leave_out: Sequence[int]) -> list[int]:
        errors = self._errors(leave_out)
        lengths = sorted(set(self.scans) - set(leave_out))
        found = []
        for before, length, after in zip(lengths, lengths[1:], lengths[2:]):
            limit = max(MAX_ERROR, MAX_ERROR_OF_GAP * (after - before))
            if abs(errors[length]) > limit:
                found.append(length)
        return found

    def _disagreement(self, leave_out: Sequence[int]) -> tuple[int, float]:
        errors = self._errors(leave_out)
        rest = [abs(e) for size, e in errors.items() if size not in leave_out]
        return len(self._too_far_off(leave_out)), sum(min(e, 1e6) for e in rest)

    @cached_property
    def problem(self) -> str:
        """Why the sizes can't be trusted, or nothing if they can."""
        if len(self.scans) < FEWEST_PEAKS:
            return "The size standard was not found."
        if self.misplaced:
            return f"The {self.misplaced[0]} bp label does not line up with the others."
        if len(self.missing) > MAX_MISSING * len(self.scans):
            some = ", ".join(map(str, self.missing[:4]))
            return f"{len(self.missing)} standard peaks were not found: {some}."
        absent = [size for size in self.sizes if size not in self.scans]
        low, high = min(self.scans.values()), max(self.scans.values())
        inside = [scan for scan in self.unexplained if low < scan < high]
        if absent and (inside or len(self.unexplained) >= MANY_UNEXPLAINED):
            return (
                f"The {absent[0]} bp peak was not found, but there are strong peaks "
                "without a label."
            )
        if len(self.scans) < MIN_FOUND * len(self.sizes):
            return f"Only {len(self.scans)} of {len(self.sizes)} peaks were found."
        return ""

    def sizes_of_scans(self, count: int) -> NDArray[np.float64]:
        """The size at each scan. Zero where there is none.

        Past the ends of the standard the last gap is continued, which is less exact.
        """
        lengths = sorted(self.scans)
        x = np.array([self.scans[s] for s in lengths], dtype=float)
        if len(x) < 2 or (np.diff(x) <= 0).any():
            return np.zeros(0)
        y = np.array(lengths, dtype=float)
        scans = np.arange(count, dtype=float)
        sizes = np.asarray(PchipInterpolator(x, y, extrapolate=False)(scans))
        before, after = scans < x[0], scans > x[-1]
        sizes[before] = y[0] + (scans[before] - x[0]) * (y[1] - y[0]) / (x[1] - x[0])
        sizes[after] = y[-1] + (scans[after] - x[-1]) * (y[-1] - y[-2]) / (
            x[-1] - x[-2]
        )
        return np.where(sizes > 0, sizes, 0.0)

    def to_dict(self) -> dict[str, Any]:
        return {
            "standard": self.standard,
            "sizes": self.sizes,
            "scans": [[size, scan] for size, scan in sorted(self.scans.items())],
            "by_hand": self.by_hand,
            "unexplained": self.unexplained,
        }

    @staticmethod
    def from_dict(data: Mapping[str, Any]) -> "Sizing":
        return Sizing(
            standard=str(data["standard"]),
            sizes=[int(size) for size in data["sizes"]],
            scans={int(size): int(scan) for size, scan in data["scans"]},
            by_hand=bool(data.get("by_hand", False)),
            unexplained=[int(scan) for scan in data.get("unexplained", [])],
        )


def standard_named(name: str) -> str | None:
    """The standard that a file says it was run with, such as "GS600LIZ"."""
    if "LIZ" in name.upper():
        for standard in STANDARDS:
            if standard.split()[1] in name:
                return standard
    return None


def standard_peaks(
    channels: Mapping[str, NDArray[np.float64]], limit: float
) -> dict[int, float]:
    """Scan and height of every peak that could belong to the size standard."""
    signal = channels.get(STANDARD_DYE, np.zeros(0))
    scans, _ = find_peaks(
        signal, height=SMALLEST_PEAK, prominence=SMALLEST_PEAK, distance=5
    )
    # The leftover primer of the standard is past the detector's limit.
    scans = np.array([s for s in scans if signal[s] < limit], dtype=int)
    if len(scans) < FEWEST_PEAKS:
        return {}
    widths = peak_widths(signal, scans, rel_height=0.5)[0]
    tallest = np.argsort(signal[scans])[::-1][:15]
    usual_height = float(np.median(signal[scans][tallest]))
    usual_width = float(np.median(widths[tallest]))
    return {
        int(scan): float(signal[scan])
        for scan, width in zip(scans, widths)
        if signal[scan] >= SMALLEST_SHARE * usual_height
        and width >= SPIKE_WIDTH * usual_width
        and not _is_leak(int(scan), signal, channels, usual_height, limit)
    }


def _is_leak(
    scan: int,
    signal: NDArray[np.float64],
    channels: Mapping[str, NDArray[np.float64]],
    usual_height: float,
    limit: float,
) -> bool:
    """Whether a low peak is only light from a very bright one in another dye."""
    if signal[scan] > usual_height / 2:
        return False
    others = [
        other[max(0, scan - 3) : scan + 4].max(initial=0.0)
        for dye, other in channels.items()
        if dye != STANDARD_DYE and len(other) == len(signal)
    ]
    brightest = max(others, default=0.0)
    return bool(brightest >= limit or brightest >= 10 * signal[scan])


def match_standard(
    peaks: Sequence[int],
    sizes: Sequence[int],
    placed: Mapping[int, int] | None = None,
) -> dict[int, int]:
    """Give each length of a standard its peak. Peaks `placed` by hand stay put.

    Finds the match with the most peaks and the steadiest speed along the whole run, by
    building it up from the shortest length. Going back and forth between single peaks
    instead goes wrong where two lengths are close together.
    """
    placed = dict(placed or {})
    sizes = sorted(sizes)
    scans = sorted({*peaks, *placed.values()})
    # The best few ways to arrive at each length and peak.
    paths: dict[tuple[int, int], list[_Path]] = {}
    best: _Path | None = None
    for i, size in enumerate(sizes):
        for k, scan in enumerate(scans):
            if placed.get(size, scan) != scan:
                continue
            if scan in placed.values() and size not in placed:
                continue
            arrivals = [
                _Path(
                    path.score + 1 - _change(path.speed, speed), speed, path, size, scan
                )
                for path, speed in _arrivals(i, k, sizes, scans, paths, placed)
                if _change(path.speed, speed) < TOO_SUDDEN
            ]
            if not any(size > other for other in placed):
                arrivals.append(_Path(1.0, 0.0, None, size, scan))
            arrivals.sort(key=lambda path: -path.score)
            paths[i, k] = arrivals[:PATHS_KEPT]
            complete = not any(size < other for other in placed)
            if arrivals and complete and (not best or arrivals[0].score > best.score):
                best = arrivals[0]
    found = {}
    while best:
        found[best.size] = best.scan
        best = best.previous
    return found if len(found) >= FEWEST_PEAKS else placed


class _Path(NamedTuple):
    score: float
    speed: float  # scans for each bp in the last gap; 0 before there is one
    previous: "_Path | None"
    size: int
    scan: int


def _arrivals(
    i: int,
    k: int,
    sizes: list[int],
    scans: list[int],
    paths: Mapping[tuple[int, int], "list[_Path]"],
    placed: Mapping[int, int],
) -> Iterator[tuple["_Path", float]]:
    """Every path that could continue to this length and peak, and the speed it needs."""
    for j in range(i - 1, max(-1, i - 2 - MOST_SKIPPED), -1):
        gap = sizes[i] - sizes[j]
        for m in range(k - 1, -1, -1):
            speed = (scans[k] - scans[m]) / gap
            if speed > FASTEST:
                break
            if speed >= SLOWEST:
                for path in paths.get((j, m), ()):
                    yield path, speed
        if sizes[j] in placed:
            break


def _change(before: float, after: float) -> float:
    """What a change of speed between two gaps costs, in peaks."""
    if not before:
        return 0.0
    return CHANGE_COST * math.log(after / before) ** 2


def find_sizing(
    peaks: Mapping[int, float],
    standard: str | None = None,
    sizes: Sequence[int] = (),
    placed: Mapping[int, int] | None = None,
) -> Sizing:
    """Recognize the standard in its peaks, which are heights by scan.

    Tries every standard if none is named. `sizes` are the lengths of an own standard,
    and `placed` are labels set by hand.
    """
    choices = dict(STANDARDS)
    if sizes:
        choices = {standard or OWN: tuple(sorted(set(sizes)))}
    elif standard in STANDARDS:
        choices = {standard: STANDARDS[standard]}
    results = [
        make_sizing(name, lengths, match_standard(list(peaks), lengths, placed), peaks)
        for name, lengths in choices.items()
    ]
    # The right standard explains the peaks that are there, and has few that are not.
    best = max(results, key=lambda s: len(s.scans) - len(s.missing) - len(s.misplaced))
    best.by_hand = bool(placed)
    return best


def sizing_in_file(
    peaks: Mapping[int, float], measured: NDArray[np.float64], standard: str | None
) -> Sizing:
    """The labels behind sizes that are already in a file."""
    results = []
    for name in [standard] if standard in STANDARDS else list(STANDARDS):
        lengths = STANDARDS[str(name)]
        scans = {}
        for length in lengths:
            near = [s for s in peaks if s < len(measured)]
            nearest = min(near, key=lambda s: abs(measured[s] - length), default=None)
            if nearest is not None and abs(measured[nearest] - length) <= 1:
                scans[length] = nearest
        results.append(make_sizing(str(name), lengths, scans, peaks))
    return max(results, key=lambda s: len(s.scans) - len(s.missing) - len(s.misplaced))


def size_trace(
    measured: NDArray[np.float64],
    channels: Mapping[str, NDArray[np.float64]],
    standard: str | None,
    limit: float,
) -> tuple[NDArray[np.float64], Sizing]:
    """The size at each scan, and how it was found.

    Sizes in the file are used if they fit its size standard. If they don't, or there are
    none, the trace is sized here.
    """
    peaks = standard_peaks(channels, limit)
    in_file = sizing_in_file(peaks, measured, standard)
    if len(measured) and not in_file.problem:
        return measured, in_file
    found = find_sizing(peaks, standard)
    if len(measured) and found.problem:
        return measured, in_file
    if len(found.scans) < FEWEST_PEAKS:
        return np.zeros(0), found
    count = max(map(len, channels.values()), default=0)
    return found.sizes_of_scans(count), found


def make_sizing(
    standard: str,
    sizes: Sequence[int],
    scans: Mapping[int, int],
    peaks: Mapping[int, float],
    by_hand: bool = False,
) -> Sizing:
    used = [peaks[scan] for scan in scans.values() if scan in peaks]
    tall = float(np.median(used)) / 2 if used else 0.0
    unexplained = [
        scan
        for scan, height in peaks.items()
        if height >= tall and scan not in scans.values()
    ]
    return Sizing(standard, list(sizes), dict(scans), by_hand, unexplained)

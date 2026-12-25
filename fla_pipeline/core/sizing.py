"""Line up samples whose sizes are all off by the same amount.

Capillaries and runs differ a little, so one sample can measure every fragment a few
tenths of a bp longer than the others do. One marker can't show that, because it could
be a different allele, but several markers off by the same amount can.
"""

from collections.abc import Iterable

import numpy as np

MIN_MARKERS = 3
MIN_SHIFT = 0.1  # bp; less makes no difference to a call
MAX_SHIFT = 0.75  # bp; more could be a different allele of a dinucleotide marker
MAX_SPREAD = 0.2  # bp; markers that disagree more than this have another problem


def shift_onto_bins(offsets: Iterable[float]) -> float:
    """How far to move one sample, given how far each marker is from its bins."""
    values = np.array(list(offsets))
    if len(values) < MIN_MARKERS:
        return 0.0
    middle = float(np.median(values))
    if float(np.median(abs(values - middle))) > MAX_SPREAD or abs(middle) > MAX_SHIFT:
        return 0.0
    return -middle


def settle(shifts: list[float], bins_are_fixed: bool) -> list[float]:
    """Keep the typical sample where it was measured, and skip tiny shifts.

    Bins set by hand are the reference themselves, so nothing is centered on them.
    """
    if not shifts:
        return []
    middle = 0.0 if bins_are_fixed else float(np.median(shifts))
    centered = [round(shift - middle, 2) if shift else 0.0 for shift in shifts]
    return [shift if abs(shift) >= MIN_SHIFT else 0.0 for shift in centered]

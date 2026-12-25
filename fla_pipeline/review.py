"""Manual review of genotype calls.

The automatic call is always kept next to the reviewed one, and every decision is
appended to a history, so a reviewed genotype can be traced back to its origin.
"""

from collections.abc import Iterable
from copy import deepcopy
from dataclasses import dataclass
from datetime import UTC, datetime
from typing import Any

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.core.peak_binner import name_peaks, reading_range
from fla_pipeline.core.peak_detector import channel_peaks
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import BLANK_IS_EMPTY, TOO_MANY, GenotypeResult
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample

DEFAULT_REVIEW_THRESHOLD = 0.8

# Which peaks under the minimum height are offered to the reviewer.
SMALLEST_CHOICE = 100.0
MOST_SMALL_PEAKS = 6

GOOD = "Good"
CHECK = "Check"
FAILED = "Failed"
TOO_MANY_PEAKS = "Too many peaks"
ACCEPTED = "Accepted"
EDITED = "Edited"
NO_CALL = "No call"
EMPTY = "Empty"  # a blank without peaks

_REVIEW_FIELDS = (
    "alleles",
    "confidence",
    "is_valid",
    "auto_alleles",
    "auto_confidence",
    "review",
)


def automatic_alleles(result: GenotypeResult) -> list[int]:
    return result.alleles if result.auto_alleles is None else result.auto_alleles


def automatic_confidence(result: GenotypeResult) -> float:
    if result.auto_confidence is None:
        return result.confidence
    return result.auto_confidence


def automatic_call_changed(result: GenotypeResult) -> bool:
    """True if calling was re-run and now disagrees with what was reviewed."""
    return bool(
        result.review
        and result.review["automatic_alleles"] != automatic_alleles(result)
    )


def call_status(
    result: GenotypeResult, threshold: float = DEFAULT_REVIEW_THRESHOLD
) -> str:
    if result.review:
        if automatic_call_changed(result):
            return CHECK
        if not result.alleles:
            return NO_CALL
        return ACCEPTED if result.alleles == automatic_alleles(result) else EDITED
    if not result.alleles:
        if result.metadata.get(BLANK_IS_EMPTY):
            return EMPTY
        return TOO_MANY_PEAKS if result.metadata.get(TOO_MANY) else FAILED
    return GOOD if result.confidence >= threshold else CHECK


def needs_review(
    result: GenotypeResult, threshold: float = DEFAULT_REVIEW_THRESHOLD
) -> bool:
    return call_status(result, threshold) in (CHECK, FAILED, TOO_MANY_PEAKS)


def review_queue(
    calls: Iterable[Call], threshold: float = DEFAULT_REVIEW_THRESHOLD
) -> list[tuple[str, str]]:
    """(sample_id, marker) of every call to check, least certain first."""
    waiting = [c for c in calls if needs_review(c.result, threshold)]
    waiting.sort(key=lambda c: automatic_confidence(c.result))
    return [(c.sample_id, c.marker) for c in waiting]


def _log(
    result: GenotypeResult, action: str, before: list[int], reviewer: str, note: str
) -> dict[str, Any]:
    entry = {
        "action": action,
        "from": list(before),
        "to": list(result.alleles),
        "automatic_alleles": list(automatic_alleles(result)),
        "reviewer": reviewer.strip(),
        "note": note.strip(),
        "time": datetime.now(UTC).isoformat(timespec="seconds"),
    }
    # Build a new list: snapshots taken for undo must not see later entries.
    result.review_history = [*result.review_history, entry]
    return entry


def record_review(
    result: GenotypeResult, alleles: list[int], reviewer: str = "", note: str = ""
) -> None:
    """Set the reviewed genotype. An empty list records a deliberate no-call."""
    if any(allele <= 0 for allele in alleles):
        raise ValueError("Allele sizes must be positive.")
    before = result.alleles
    auto, auto_confidence = automatic_alleles(result), automatic_confidence(result)
    result.auto_alleles, result.auto_confidence = list(auto), auto_confidence
    _apply_alleles(result, sorted(alleles))
    if not alleles:
        action = "no call"
    else:
        action = "accepted" if result.alleles == auto else "edited"
    result.review = _log(result, action, before, reviewer, note)


def _apply_alleles(result: GenotypeResult, alleles: list[int]) -> None:
    # A person has decided, so downstream confidence filters must not drop the call.
    result.alleles = alleles
    result.confidence = 1.0 if alleles else 0.0
    result.is_valid = bool(alleles)


def reset_review(result: GenotypeResult, reviewer: str = "") -> None:
    """Return to the automatic call, keeping the history."""
    if not result.review:
        return
    before = result.alleles
    result.alleles = list(automatic_alleles(result))
    result.confidence = automatic_confidence(result)
    result.is_valid = bool(result.alleles)
    result.auto_alleles = result.auto_confidence = result.review = None
    _log(result, "reset", before, reviewer, "")


def snapshot(result: GenotypeResult) -> dict[str, Any]:
    return {name: deepcopy(getattr(result, name)) for name in _REVIEW_FIELDS}


def undo_review(
    result: GenotypeResult, previous: dict[str, Any], reviewer: str = ""
) -> None:
    before = result.alleles
    for name in _REVIEW_FIELDS:
        setattr(result, name, deepcopy(previous[name]))
    _log(result, "undone", before, reviewer, "")


def carry_over_reviews(
    previous: dict[str, GenotypeResult] | None, new: dict[str, GenotypeResult]
) -> None:
    """Keep manual decisions when genotype calling is run again."""
    for marker, old in (previous or {}).items():
        result = new.get(marker)
        if result is None:
            continue
        result.review_history = list(old.review_history)
        if old.review:
            result.auto_alleles = result.alleles
            result.auto_confidence = result.confidence
            result.review = old.review
            _apply_alleles(result, list(old.alleles))


@dataclass(frozen=True)
class Candidate:
    """A peak a person can choose as an allele."""

    position: float
    intensity: float
    ignored: str = ""  # why calling did not consider it


def candidate_peaks(
    sample: Sample, marker: MarkerConfig, config: GlobalConfig
) -> dict[int, Candidate]:
    """Every peak that could be an allele, by name, including those calling ignored."""
    cfg = GlobalConfig(**marker.merged_with_global(config))
    detected = name_peaks((sample.peaks or {}).get(marker.channel, []), marker, cfg)
    candidates = {n: Candidate(p.position, p.intensity) for n, p in detected.items()}

    removed = [
        Peak(size, height, note=reason)
        for size, height, reason in (sample.suppressed_peaks or {}).get(
            marker.channel, []
        )
    ]
    for name, peak in name_peaks(removed, marker, cfg).items():
        candidates.setdefault(name, Candidate(peak.position, peak.intensity, peak.note))

    for name, peak in _small_peaks(sample, marker, cfg).items():
        reason = "below the minimum height"
        candidates.setdefault(name, Candidate(peak.position, peak.intensity, reason))
    return dict(sorted(candidates.items()))


def _small_peaks(
    sample: Sample, marker: MarkerConfig, config: GlobalConfig
) -> dict[int, Peak]:
    """The clearest few peaks under the minimum height."""
    if sample.trace is None or marker.channel not in sample.trace.channels:
        return {}
    smap, signal = sample.trace.smap, sample.trace.channels[marker.channel]
    length = min(len(smap), len(signal))
    low, high = reading_range(marker, config)
    window = (smap[:length] >= low) & (smap[:length] <= high)
    if window.sum() < 3:
        return {}
    smap, signal = smap[:length][window], signal[:length][window]
    floor = max(SMALLEST_CHOICE, 0.05 * float(signal.max()))
    found = channel_peaks(smap, signal, floor, config, min_prominence=floor / 2)
    small = [p for p in found if p.intensity < config.min_peak_height]
    small = sorted(small, key=lambda p: p.intensity, reverse=True)[:MOST_SMALL_PEAKS]
    return name_peaks(small, marker, config)

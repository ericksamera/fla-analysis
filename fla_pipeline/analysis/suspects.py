"""The calls behind a warning about a marker: which ones to look at first."""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np

from fla_pipeline.analysis.marker_check import (
    DROPOUT,
    HIDDEN,
    MISSING,
    STUTTER,
    TOO_MANY,
)
from fla_pipeline.config import MarkerConfig
from fla_pipeline.models.call import Call, genotype_text
from fla_pipeline.project import Project
from fla_pipeline.review import Candidate, candidate_peaks

STUTTER_SHARE = 0.3  # of the allele; less is ordinary stutter
WEAK_SHARE = 0.6  # of a typical homozygote


@dataclass(frozen=True)
class Suspect:
    sample_id: str
    genotype: str
    why: str
    weight: float  # the most suspicious are the highest


Peaks = dict[int, Candidate]


def suspects(project: Project, marker: MarkerConfig, sign: str) -> list[Suspect]:
    """Calls that could be wrong in the way this sign points to. Reviewed ones are not."""
    find = _FINDERS.get(sign)
    if find is None:
        return []
    calls = [
        call
        for call in project.calls()
        if call.marker == marker.marker and not call.role and not call.result.review
    ]
    peaks = {
        call.sample_id: candidate_peaks(
            project.samples[call.sample_id], marker, project.config
        )
        for call in calls
    }
    return sorted(find(calls, peaks, marker.repeat_unit or 1), key=lambda s: -s.weight)


def _height(call: Call, peaks: dict[str, Peaks]) -> float:
    found = peaks[call.sample_id].get(call.alleles[0])
    return found.intensity if found else 0.0


def _homozygotes(calls: list[Call]) -> list[Call]:
    return [c for c in calls if len(c.alleles) == 2 and len(set(c.alleles)) == 1]


def _stutter(calls: list[Call], peaks: dict[str, Peaks], repeat: int) -> list[Suspect]:
    """Homozygotes with a tall peak one repeat away."""
    found = []
    for call in _homozygotes(calls):
        allele, height = call.alleles[0], _height(call, peaks)
        beside = [
            (peak.intensity / height, name)
            for name, peak in peaks[call.sample_id].items()
            if height and abs(name - allele) == repeat
        ]
        share, name = max(beside, default=(0.0, 0))
        if share >= STUTTER_SHARE:
            pair = genotype_text(sorted([allele, name]))
            why = f"{name} is {share:.0%} as tall: could be {pair}"
            found.append(_suspect(call, why, share))
    return found


def _dropout(calls: list[Call], peaks: dict[str, Peaks], repeat: int) -> list[Suspect]:
    """Homozygotes with a small peak at a longer size."""
    found = []
    for call in _homozygotes(calls):
        allele, height = call.alleles[0], _height(call, peaks)
        longer = [
            (peak.intensity / height, name)
            for name, peak in peaks[call.sample_id].items()
            if height and name >= allele + repeat
        ]
        if longer:
            share, name = max(longer)
            pair = genotype_text([allele, name])
            why = f"Small peak at {name}, {share:.0%} as tall: could be {pair}"
            found.append(_suspect(call, why, share))
    return found


def _hidden(calls: list[Call], peaks: dict[str, Peaks], repeat: int) -> list[Suspect]:
    """Samples without a genotype, and homozygotes that are weak for having two copies."""
    alike = _homozygotes(calls)
    typical = float(np.median([_height(c, peaks) for c in alike])) if alike else 0.0
    found = _missing(calls, peaks, repeat)
    for call in alike:
        height = _height(call, peaks)
        if typical and height < WEAK_SHARE * typical:
            why = f"Weak for two copies: {height:,.0f}, where {typical:,.0f} is typical"
            found.append(_suspect(call, why, 1 - height / typical))
    return found


def _missing(calls: list[Call], peaks: dict[str, Peaks], repeat: int) -> list[Suspect]:
    return [
        _suspect(call, call.result.qc_flags[0] if call.result.qc_flags else "", 2.0)
        for call in calls
        if not call.alleles
    ]


def _too_many(calls: list[Call], peaks: dict[str, Peaks], repeat: int) -> list[Suspect]:
    """Heterozygotes whose shorter allele could be stutter."""
    found = []
    for call in calls:
        if len(call.alleles) != 2 or call.alleles[1] - call.alleles[0] != repeat:
            continue
        short, long = (peaks[call.sample_id].get(a) for a in call.alleles)
        if short and long and short.intensity < long.intensity:
            share = short.intensity / long.intensity
            pair = genotype_text([call.alleles[1]] * 2)
            why = f"{call.alleles[0]} is only {share:.0%} as tall: could be {pair}"
            found.append(_suspect(call, why, 1 - share))
    return found


def _suspect(call: Call, why: str, weight: float) -> Suspect:
    return Suspect(call.sample_id, genotype_text(call.alleles), why, weight)


Finder = Callable[[list[Call], dict[str, Peaks], int], list[Suspect]]
_FINDERS: dict[str, Finder] = {
    STUTTER: _stutter,
    DROPOUT: _dropout,
    HIDDEN: _hidden,
    MISSING: _missing,
    TOO_MANY: _too_many,
}

"""Repeated samples, controls and blanks: what is known beforehand about a plate.

None of these count in results. They show whether the other genotypes can be trusted.
"""

import re
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import NamedTuple

from scipy.stats import beta

from fla_pipeline.calling.peak_list import unsure_peaks
from fla_pipeline.models.call import genotype_text
from fla_pipeline.models.genotype import (
    BLANK_IS_EMPTY,
    PEAK_LIST,
    TOO_MANY,
    GenotypeResult,
)
from fla_pipeline.models.sample import BLANK, CONTROL, SAMPLE, Sample, sample_labels
from fla_pipeline.pools import name_without_pool, suggest_pools
from fla_pipeline.review import (
    DEFAULT_REVIEW_THRESHOLD,
    automatic_alleles,
    automatic_confidence,
)

# In `metadata`: a clear call that a repeat of the same sample disagrees with.
DISAGREES = "repeat_disagrees"

BLANK_NAME = re.compile(r"(ntc|blank|neg|negative|water|h2o)\d*", re.IGNORECASE)
CONTROL_NAME = re.compile(r"(control|ctrl|pos|positive)\d*", re.IGNORECASE)
REPEAT_ENDING = re.compile(
    r"[\s_-]*(rep|repeat|replicate|dup|duplicate)[\s_-]*\d*$", re.IGNORECASE
)


# --- Which samples these are ---


class Role(NamedTuple):
    kind: str
    repeat_of: str  # the sample_id of the original
    pool: str
    name: str


def original_of(sample_id: str, samples: Mapping[str, Sample]) -> str | None:
    """The sample this one repeats, if it is still in the project."""
    original = samples[sample_id].repeat_of
    return original if original in samples and original != sample_id else None


def settle_repeats(samples: Mapping[str, Sample]) -> None:
    """Point every repeat at the first run, also if it was set to another repeat."""
    for sample_id, sample in samples.items():
        passed = [sample_id]
        while following := original_of(passed[-1], samples):
            if following in passed:  # a circle has no first run, so start here
                sample.repeat_of = ""
                break
            passed.append(following)
        else:
            sample.repeat_of = passed[-1] if len(passed) > 1 else ""


def role_text(sample_id: str, samples: Mapping[str, Sample]) -> str:
    """Why a sample does not count in results, or nothing if it does."""
    sample = samples[sample_id]
    if sample.kind != SAMPLE:
        return sample.kind
    original = original_of(sample_id, samples)
    return f"Repeat of {samples[original].name}" if original else ""


def suggest_roles(
    samples: Mapping[str, Sample], pools: Sequence[str] = ()
) -> dict[str, Role]:
    """What the names say. Only a suggestion: names can mean something else.

    `pools` are the ones in use. Files of one sample in two pools are not repeats.
    """
    new_pools = suggest_pools(samples, pools)
    before = {i: Role(s.kind, s.repeat_of, s.pool, s.name) for i, s in samples.items()}
    found = dict(before)
    for sample_id, pool in new_pools.items():
        name = name_without_pool(samples[sample_id])
        found[sample_id] = found[sample_id]._replace(pool=pool, name=name)

    originals: dict[tuple[str, str], str] = {}
    for sample_id, role in found.items():
        if role.kind != SAMPLE or role.repeat_of:
            continue
        words = re.split(r"[\W_]+", f"{role.name} {sample_id}")
        if any(map(BLANK_NAME.fullmatch, words)):
            found[sample_id] = role._replace(kind=BLANK)
        elif any(map(CONTROL_NAME.fullmatch, words)):
            found[sample_id] = role._replace(kind=CONTROL)
        elif not REPEAT_ENDING.search(role.name):
            first = originals.setdefault((role.name.lower(), role.pool), sample_id)
            if first != sample_id:
                found[sample_id] = role._replace(repeat_of=first)
    for sample_id, role in found.items():
        base = REPEAT_ENDING.sub("", role.name).lower()
        if role.kind == SAMPLE and not role.repeat_of and base != role.name.lower():
            original = originals.get((base, role.pool), "")
            found[sample_id] = role._replace(repeat_of=original)
    return {i: role for i, role in found.items() if role != before[i]}


def well_place(sample: Sample) -> tuple[str, int, int] | None:
    """Plate, row and column, if the file says where the sample was."""
    trace = sample.trace
    found = re.fullmatch(r"([A-P])0*(\d+)", trace.well.upper()) if trace else None
    if trace is None or found is None:
        return None
    return trace.plate, ord(found[1]), int(found[2])


def likely_sources(blank_id: str, samples: Mapping[str, Sample]) -> list[str]:
    """Samples in the wells around a blank that have all of its alleles."""
    blank = samples[blank_id]
    place = well_place(blank)
    results = blank.marker_results or {}
    alleles = {name: set(r.alleles) for name, r in results.items() if r.alleles}
    if place is None or not alleles:
        return []
    found = []
    for sample_id, sample in samples.items():
        other = well_place(sample)
        if other is None or sample_id == blank_id or other[0] != place[0]:
            continue
        if max(abs(other[1] - place[1]), abs(other[2] - place[2])) > 1:
            continue
        there = sample.marker_results or {}
        if all(
            name in there and wanted <= set(there[name].alleles)
            for name, wanted in alleles.items()
        ):
            found.append(sample_id)
    return found


# --- While calling ---


def check_known(
    samples: Sequence[Sample], called: Sequence[Mapping[str, GenotypeResult]]
) -> None:
    """Send calls to review that a blank or a repeat shows to be doubtful."""
    by_id = {sample.sample_id: sample for sample in samples}
    results = dict(zip(by_id, called))
    for sample_id, sample in by_id.items():
        if sample.kind == BLANK:
            _check_blank(results[sample_id])

    labels = sample_labels(by_id)
    differing: list[tuple[GenotypeResult, str, GenotypeResult]] = []
    for sample_id, sample in by_id.items():
        original = original_of(sample_id, by_id)
        if original is None or BLANK in (sample.kind, by_id[original].kind):
            continue
        for marker, second in results[sample_id].items():
            first = results[original].get(marker)
            if first is None or not (_is_sure(first) and _is_sure(second)):
                continue
            if first.alleles != second.alleles:
                differing.append((first, labels[sample_id], second))
                differing.append((second, labels[original], first))
    # All are compared before any is changed, since a sample can have many repeats.
    reasons = [
        (result, f"{name} is the same sample, but was called {text} here.")
        for result, name, text in (
            (result, name, genotype_text(other.alleles))
            for result, name, other in differing
        )
    ]
    for result, reason in reasons:
        result.metadata[DISAGREES] = True
        result.add_doubt(reason)


def _check_blank(results: Mapping[str, GenotypeResult]) -> None:
    for result in results.values():
        if result.alleles or result.metadata.get(TOO_MANY):
            result.add_doubt(
                "This is a blank, but it has peaks here. Other samples may be "
                "contaminated too."
            )
        else:
            result.metadata[BLANK_IS_EMPTY] = True


def _is_sure(result: GenotypeResult) -> bool:
    """A clear automatic genotype, before its repeat was looked at."""
    return (
        result.strategy != PEAK_LIST
        and bool(automatic_alleles(result))
        and (
            automatic_confidence(result) >= DEFAULT_REVIEW_THRESHOLD
            or bool(result.metadata.get(DISAGREES))
        )
    )


# --- Comparing ---


@dataclass(frozen=True)
class Difference:
    marker: str
    first: str  # the original or expected genotype
    second: str
    moved: int | None  # bp, if every allele differs by the same number


@dataclass
class Comparison:
    sample_id: str
    against: str  # the original's sample_id, or empty for a control
    compared: list[str] = field(default_factory=list)  # markers
    differences: list[Difference] = field(default_factory=list)
    skipped: list[str] = field(default_factory=list)  # without a usable genotype

    @property
    def moved(self) -> int | None:
        """How many bp longer all alleles are, if that explains every difference."""
        moves = {d.moved for d in self.differences}
        # One marker alone could just as well have another genotype.
        enough = len(self.differences) == len(self.compared) >= 2
        return moves.pop() if enough and len(moves) == 1 else None


def compare_repeats(
    samples: Mapping[str, Sample], markers: Sequence[str]
) -> list[Comparison]:
    """Every repeat beside its original, with reviews taken into account."""
    found = []
    for sample_id, sample in samples.items():
        original = original_of(sample_id, samples)
        if original is None or BLANK in (sample.kind, samples[original].kind):
            continue
        first, second = samples[original].marker_results, sample.marker_results
        comparison = Comparison(sample_id, original)
        for marker in markers:
            one, other = (first or {}).get(marker), (second or {}).get(marker)
            if one is None or other is None:
                continue
            if not (_is_usable(one) and _is_usable(other)):
                comparison.skipped.append(marker)
                continue
            leave_out = {*unsure_peaks(one), *unsure_peaks(other)}
            _add(
                comparison,
                marker,
                [a for a in one.alleles if a not in leave_out],
                [a for a in other.alleles if a not in leave_out],
            )
        found.append(comparison)
    return found


def compare_controls(
    samples: Mapping[str, Sample], markers: Sequence[str]
) -> list[Comparison]:
    """Every control beside the genotypes a person expects."""
    found = []
    for sample_id, sample in samples.items():
        if sample.kind != CONTROL:
            continue
        comparison = Comparison(sample_id, "")
        for marker in markers:
            expected = sample.expected.get(marker)
            result = (sample.marker_results or {}).get(marker)
            if not expected or result is None:
                continue
            if result.alleles:
                _add(comparison, marker, expected, result.alleles)
            else:
                comparison.skipped.append(marker)
        found.append(comparison)
    return found


def _is_usable(result: GenotypeResult) -> bool:
    if result.review or result.strategy == PEAK_LIST:
        return bool(result.alleles)
    return _is_sure(result)


def _add(
    comparison: Comparison, marker: str, first: list[int], second: list[int]
) -> None:
    comparison.compared.append(marker)
    if first == second:
        return
    moves = {b - a for a, b in zip(first, second)}
    moved = moves.pop() if len(first) == len(second) and len(moves) == 1 else None
    comparison.differences.append(
        Difference(marker, genotype_text(first), genotype_text(second), moved)
    )


class Agreement(NamedTuple):
    different: int  # alleles
    compared: int
    low: float  # where the true share can be, with 95% confidence
    high: float


def agreement(samples: Mapping[str, Sample]) -> Agreement:
    """How often clear automatic calls of repeats disagree.

    Reviews don't count, since the samples that were not repeated got none of the
    corrections that a repeat leads to.
    """
    different = compared = 0
    for sample_id, sample in samples.items():
        original = original_of(sample_id, samples)
        if original is None or BLANK in (sample.kind, samples[original].kind):
            continue
        for marker, second in (sample.marker_results or {}).items():
            first = (samples[original].marker_results or {}).get(marker)
            if first is None or not (_is_sure(first) and _is_sure(second)):
                continue
            one, other = Counter(automatic_alleles(first)), automatic_alleles(second)
            compared += len(other)
            different += len(other) - (one & Counter(other)).total()
    same = compared - different
    low = float(beta.ppf(0.025, different, same + 1)) if different else 0.0
    high = float(beta.ppf(0.975, different + 1, same)) if same else 1.0
    return Agreement(different, compared, low, high)

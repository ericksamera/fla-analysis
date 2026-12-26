"""Signs that a marker gives wrong genotypes, in the way of Micro-Checker.

A person with two alleles can look as if they had one: because stutter hid the other
(it is one repeat away), because the longer one was too faint (they are far apart), or
because it never amplifies (at any distance). So too few heterozygotes is the first sign,
and which ones are missing says why. Alleles are shuffled among the samples of each
population to see what chance does.

van Oosterhout and others (2004); hidden alleles as in Kalinowski and Taper (2006).
"""

from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass

import numpy as np

from fla_pipeline.analysis.allele_counts import count_alleles
from fla_pipeline.analysis.distance import is_usable
from fla_pipeline.analysis.diversity import heterozygosity
from fla_pipeline.analysis.hwe_analysis import holm
from fla_pipeline.config import DistanceConfig, MarkerConfig
from fla_pipeline.models.call import Call

FEWEST_GENOTYPES = 20  # fewer show nothing but the worst problems
SHUFFLES = 5_000
BATCH = 1_000
UNLIKELY = 0.05
ONE_SIDE = UNLIKELY / 2  # too few and too many are both looked at
MANY_MISSING = 0.2

STUTTER = "stutter"
DROPOUT = "dropout"
HIDDEN = "hidden"
TOO_MANY = "too many heterozygotes"
MISSING = "missing"
ONE_ALLELE = "one allele"
TOO_FEW = "too few samples"
PEAKS = "peak list"


@dataclass(frozen=True)
class Shuffled:
    """How often chance gives something at least as extreme."""

    few_heterozygotes: float
    many_heterozygotes: float
    few_neighbors: float  # heterozygotes one repeat apart, among all heterozygotes
    small_distances: float  # between the alleles of heterozygotes


@dataclass(frozen=True)
class MarkerCheck:
    marker: str
    signs: tuple[str, ...]  # the constants above; empty if nothing is unusual
    genotypes: int
    found: float | None = None  # heterozygotes
    expected: float | None = None
    hidden: float | None = None  # estimated share of alleles that are not seen
    missing: float = 0.0  # share of samples without a genotype
    p_value: float | None = None  # too few heterozygotes, corrected for all markers

    @property
    def is_suspect(self) -> bool:
        return bool(set(self.signs) - {TOO_FEW, PEAKS})


def shuffle_test(
    populations: Iterable[Sequence[Sequence[int]]],
    repeat: int,
    shuffles: int = SHUFFLES,
) -> Shuffled:
    """Compare genotypes with shuffled alleles, within each population."""
    groups = [np.array(group) for group in populations if len(group)]
    observed = np.sum([_measure(group[None], repeat) for group in groups], axis=0)[0]
    random = np.random.default_rng(0)  # the same data always gives the same answer
    parts = []
    for _ in range(0, shuffles, BATCH):
        total = np.zeros((BATCH, 3))
        for group in groups:
            alleles = np.tile(group.ravel(), (BATCH, 1))
            shuffled = random.permuted(alleles, axis=1).reshape(BATCH, -1, 2)
            total += _measure(shuffled, repeat)
        parts.append(total)
    chance = np.concatenate(parts)

    def share(extreme: np.ndarray) -> float:
        return float((extreme.sum() + 1) / (len(chance) + 1))

    mixed = np.maximum(1, chance[:, 0])
    near, distance = chance[:, 1] / mixed, chance[:, 2] / mixed
    count = max(1.0, observed[0])
    # Shares among fewer heterozygotes vary more, and a suspect marker has fewer.
    wider = np.sqrt(np.maximum(1, mixed.mean() / count))
    near = near.mean() + (near - near.mean()) * wider
    distance = distance.mean() + (distance - distance.mean()) * wider
    return Shuffled(
        few_heterozygotes=share(chance[:, 0] <= observed[0]),
        many_heterozygotes=share(chance[:, 0] >= observed[0]),
        few_neighbors=share(near <= observed[1] / count + 1e-9),
        small_distances=share(distance <= observed[2] / count + 1e-9),
    )


def _measure(genotypes: np.ndarray, repeat: int) -> np.ndarray:
    """Heterozygotes, those one repeat apart, and the sum of all distances."""
    apart = np.abs(genotypes[..., 0] - genotypes[..., 1])
    steps = np.round(apart / repeat)
    return np.stack(
        [(apart > 0).sum(axis=1), (steps == 1).sum(axis=1), apart.sum(axis=1)], axis=1
    ).astype(float)


def hidden_share(genotypes: Sequence[Sequence[int]]) -> float:
    """Share of alleles that never amplify, if they explain all missing heterozygotes.

    Someone with one such allele looks like a homozygote, and someone with two gives no
    genotype at all. As others give none for other reasons, only those with a genotype
    are used (maximum likelihood, by the EM algorithm).
    """
    pairs = np.array(genotypes)
    names, codes = np.unique(pairs, return_inverse=True)
    codes = codes.reshape(-1, 2)
    alike = codes[:, 0] == codes[:, 1]
    copies = np.bincount(codes.ravel(), minlength=len(names)).astype(float)
    homozygotes = np.bincount(codes[alike, 0], minlength=len(names)).astype(float)
    hidden = 0.1
    seen = (1 - hidden) * copies / copies.sum()
    for _ in range(500):
        # Homozygotes that carry one hidden allele, and people without a genotype.
        carriers = homozygotes * 2 * hidden / (seen + 2 * hidden)
        unseen = len(pairs) * hidden**2 / (1 - hidden**2)
        total = 2 * (len(pairs) + unseen)
        before = hidden
        hidden = float((carriers.sum() + 2 * unseen) / total)
        seen = (copies - carriers) / total
        if abs(hidden - before) < 1e-6:
            break
    return hidden


def check_markers(
    calls: list[Call], markers: Sequence[MarkerConfig], config: DistanceConfig
) -> list[MarkerCheck]:
    """Check every marker, from the calls that results would use.

    A doubtful call is not counted as missing, since there is a genotype.
    """
    genotypes: dict[str, dict[str, list[list[int]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    tested: dict[str, int] = defaultdict(int)
    without: dict[str, int] = defaultdict(int)
    lists = {m.marker for m in markers if m.lists_peaks}
    usable = []
    for call in calls:
        tested[call.marker] += 1
        without[call.marker] += not call.alleles
        if call.marker in lists or not is_usable(call.result, config):
            continue
        if len(call.alleles) == 2:
            usable.append(call)
            genotypes[call.marker][call.population].append(call.alleles)
    counts = {c.marker: c for c in count_alleles(usable)}
    sizes = {name: sum(map(len, g.values())) for name, g in genotypes.items()}
    testable = [
        m
        for m in markers
        if sizes.get(m.marker, 0) >= FEWEST_GENOTYPES
        and len(counts[m.marker].alleles) > 1
    ]
    results = {
        m.marker: shuffle_test(genotypes[m.marker].values(), m.repeat_unit or 1)
        for m in testable
    }
    few = holm({name: r.few_heterozygotes for name, r in results.items()})
    many = holm({name: r.many_heterozygotes for name, r in results.items()})

    checks = []
    for marker in markers:
        name = marker.marker
        missing = without[name] / tested[name] if tested[name] else 0.0
        if marker.lists_peaks:
            checks.append(MarkerCheck(name, (PEAKS,), 0, missing=missing))
            continue
        size = sizes.get(name, 0)
        signs: list[str] = []
        found = expected = hidden = None
        if name in counts and size:
            per_population = heterozygosity(counts[name])
            found, expected = _average(per_population, counts[name].samples)
        if size and len(counts[name].alleles) == 1:
            signs.append(ONE_ALLELE)
        elif name not in results:
            signs.append(TOO_FEW)
        else:
            if few[name] < ONE_SIDE:
                signs.append(_cause(results[name]))
            elif many[name] < ONE_SIDE:
                signs.append(TOO_MANY)
            groups = list(genotypes[name].values())
            hidden = sum(hidden_share(g) * len(g) for g in groups) / size
        if tested[name] >= FEWEST_GENOTYPES and missing > MANY_MISSING:
            signs.append(MISSING)
        checks.append(
            MarkerCheck(
                name,
                tuple(signs),
                size,
                found,
                expected,
                hidden,
                missing,
                few.get(name),
            )
        )
    return checks


def _cause(result: Shuffled) -> str:
    """Which heterozygotes are missing: neighbors, distant ones, or all alike."""
    if min(result.few_neighbors, result.small_distances) >= UNLIKELY:
        return HIDDEN
    return STUTTER if result.few_neighbors <= result.small_distances else DROPOUT


def _average(
    values: tuple[np.ndarray, np.ndarray], samples: np.ndarray
) -> tuple[float | None, float | None]:
    """Over populations, by their number of samples."""
    known = ~np.isnan(values[0]) & ~np.isnan(values[1])
    if not known.any():
        return None, None
    found, expected = (
        float(np.average(v[known], weights=samples[known])) for v in values
    )
    return found, expected


def affects_most(checks: Sequence[MarkerCheck]) -> bool:
    """Too few heterozygotes of every kind in most markers comes from the samples.

    Stutter and faint alleles are problems of a marker, however many have them.
    """
    tested = [c for c in checks if c.p_value is not None]
    few = [c for c in tested if HIDDEN in c.signs]
    return len(tested) >= 4 and len(few) > len(tested) / 2

import math
from collections import Counter, defaultdict
from dataclasses import dataclass

from fla_pipeline.models.call import Call


@dataclass(frozen=True)
class HweResult:
    marker: str
    allele_frequencies: dict[int, float]  # most common first
    p_value: float | None = None
    message: str = ""  # why there is no p-value


def compute_hwe_stats(calls: list[Call]) -> list[HweResult]:
    """Allele frequencies per marker, with a Hardy-Weinberg test where possible."""
    genotypes: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for call in calls:
        # Failed calls and haploid genotypes cannot contribute to the test.
        if len(call.alleles) == 2:
            first, second = sorted(call.alleles)
            genotypes[call.marker].append((first, second))
    return [_test_marker(marker, found) for marker, found in sorted(genotypes.items())]


def _test_marker(marker: str, genotypes: list[tuple[int, int]]) -> HweResult:
    counts = Counter(allele for pair in genotypes for allele in pair)
    frequencies = {a: n / counts.total() for a, n in counts.most_common()}
    if len(frequencies) != 2:
        message = "HWE test only available for biallelic markers."
        return HweResult(marker, frequencies, message=message)

    a, b = sorted(frequencies)
    p, q = frequencies[a], frequencies[b]
    expected = {(a, a): p**2, (a, b): 2 * p * q, (b, b): q**2}
    expected = {pair: share * len(genotypes) for pair, share in expected.items()}
    if min(expected.values()) < 1:
        message = "HWE test skipped (expected counts too low)."
        return HweResult(marker, frequencies, message=message)

    observed = Counter(genotypes)
    statistic = sum((observed[g] - n) ** 2 / n for g, n in expected.items())
    # Chi-square tail with 1 df: one allele frequency is estimated from the data.
    p_value = math.erfc(math.sqrt(statistic / 2))
    return HweResult(marker, frequencies, p_value=p_value)

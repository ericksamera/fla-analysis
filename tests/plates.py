"""Simulated plates with known genotypes, to measure how often calling is right.

Alleles are often neighbors, because that is the hard case for microsatellites. The
artifacts are more common than on a good real plate, so these numbers only show whether
a change helps. They say nothing about the error rate of real data.
"""

from collections import Counter
from typing import NamedTuple

import numpy as np

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

SIZES = np.arange(60, 320, 0.1)
STANDARD = (75, 100, 139, 150, 160, 200, 250, 300)
PEAK_SD = 0.24  # bp
DETECTOR_LIMIT = 32_000


class Locus(NamedTuple):
    dye: str
    repeat: int
    low: int
    high: int
    step: float  # measured bp for each repeat
    start: float  # where the first allele is measured, above `low`
    stutter: float


LOCI = {
    "di1": Locus("6-FAM", 2, 90, 130, 1.95, 0.0, 0.35),
    "di2": Locus("VIC", 2, 95, 141, 2.0, 0.7, 0.3),
    "tri": Locus("NED", 3, 100, 145, 2.97, 0.4, 0.12),
    "tet": Locus("PET", 4, 102, 160, 3.98, 0.5, 0.08),
    "di3": Locus("6-FAM", 2, 180, 230, 1.96, 0.9, 0.4),
    "tet2": Locus("VIC", 4, 185, 245, 4.03, 0.2, 0.07),
}


def bell(size: float, height: float, sd: float = PEAK_SD) -> np.ndarray:
    return height * np.exp(-((SIZES - size) ** 2) / (2 * sd**2))


def plate(
    seed: int, samples: int = 24, spikes: float = 0, shift: float = 0
) -> tuple[Project, dict[tuple[str, str], list[int]]]:
    """A plate and its true genotypes, as repeat counts.

    `spikes` is the mean number per sample, and `shift` how much sizes vary (bp).
    """
    random = np.random.default_rng(seed)
    alleles = {
        name: (random.integers(2, 5), random.dirichlet(np.ones(6) * 1.5))
        for name in LOCI
    }
    truth, project = {}, Project()
    for number in range(samples):
        sample_id = f"s{number}"
        dyes = {dye: np.zeros_like(SIZES) for dye in ("6-FAM", "VIC", "NED", "PET")}
        brightness = random.normal(9.2, 0.6)
        moved = random.normal(0, shift)
        for name, locus in LOCI.items():
            first, shares = alleles[name]
            pair = np.sort(first + random.choice(6, 2, p=shares))
            truth[sample_id, name] = [int(a) for a in pair]
            height = np.exp(brightness + random.normal(0, 0.3))
            for allele in pair:
                size = locus.low + locus.start + allele * locus.step + moved
                size += random.normal(0, 0.08)
                stutter = locus.stutter * random.uniform(0.8, 1.2)
                for repeats, share in ((0, 1.0), (-1, stutter), (-2, 0.8 * stutter**2)):
                    dyes[locus.dye] += bell(size + repeats * locus.step, height * share)
                height *= random.uniform(0.45, 1)
        for _ in range(random.poisson(spikes)):
            size, height = random.uniform(85, 250), random.uniform(1_500, 8_000)
            for signal in dyes.values():
                signal += bell(size, height * random.uniform(0.6, 1.2), sd=0.07)
        channels = {
            dye: np.minimum(signal, DETECTOR_LIMIT) + random.normal(0, 25, len(SIZES))
            for dye, signal in dyes.items()
        }
        channels["LIZ"] = np.sum([bell(size, 1_500) for size in STANDARD], axis=0)
        project.samples[sample_id] = Sample(
            sample_id, f"{sample_id}.fsa", trace=Trace(sample_id, SIZES, channels)
        )
    project.markers = [
        MarkerConfig(
            marker=name,
            channel=locus.dye,
            repeat_unit=locus.repeat,
            bins=(locus.low, locus.high),
        )
        for name, locus in LOCI.items()
    ]
    project.call_all()
    return project, truth


def accuracy(
    project: Project, truth: dict[tuple[str, str], list[int]]
) -> tuple[float, float]:
    """Share of genotypes that are right, and of "Good" ones that are wrong."""
    right = good = wrong_but_good = 0
    for marker, locus in LOCI.items():
        calls = [c for c in project.calls() if c.marker == marker]
        expected = [
            [a * locus.repeat for a in truth[c.sample_id, marker]] for c in calls
        ]
        # Allele names start anywhere, so compare them from the most common difference.
        differences = Counter(
            called - true
            for call, pair in zip(calls, expected)
            for called, true in zip(call.alleles, pair)
        )
        start = differences.most_common(1)[0][0]
        for call, pair in zip(calls, expected):
            correct = [a - start for a in call.alleles] == pair
            is_good = review.call_status(call.result) == review.GOOD
            right += correct
            good += is_good
            wrong_but_good += is_good and not correct
    return right / len(truth), wrong_but_good / max(1, good)

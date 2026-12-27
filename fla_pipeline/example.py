"""A made-up plate, to try the app with. It has some of the problems of a real one."""

from typing import NamedTuple

import numpy as np
from numpy.typing import NDArray

from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.size_standard import (
    GS500,
    STANDARD_DYE,
    STANDARDS,
    sizing_in_file,
    standard_peaks,
)
from fla_pipeline.models.sample import BLANK, Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

EXAMPLE = "Example, made-up samples"  # the project's name
SIZES = np.arange(30, 520, 0.1)
PEAK_SD = 0.24  # bp
NOISE = 20.0


class Locus(NamedTuple):
    name: str
    dye: str
    repeat: int
    first: int  # shortest allele
    stutter: float  # share of the allele's height


LOCI = (
    Locus("Ex01", "6-FAM", 3, 126, 0.10),
    Locus("Ex02", "6-FAM", 2, 204, 0.30),
    Locus("Ex03", "VIC", 4, 116, 0.06),
    Locus("Ex04", "VIC", 3, 210, 0.12),
    Locus("Ex05", "NED", 2, 142, 0.25),
    Locus("Ex06", "PET", 4, 188, 0.07),
)
ALLELES = 7  # at each locus
POPULATIONS = {"North": 14, "Lake": 13, "South": 13}  # samples in each

# What a person should find in it.
FAILED = "North-05"
FAR_ALLELE = "Lake-04"  # in Ex01, from something else
SPLIT = "South-03"  # an allele of Ex04, with and without its extra base
REPEATED = "Lake-02"
NO_DNA = "NTC"

Genotype = dict[str, list[int]]  # sizes by locus


def example_project() -> Project:
    random = np.random.default_rng(4)
    usual = {locus.name: random.dirichlet(np.ones(ALLELES)) for locus in LOCI}
    project = Project(name=EXAMPLE)
    for population, count in POPULATIONS.items():
        shares = {n: random.dirichlet(0.2 + 6 * share) for n, share in usual.items()}
        for number in range(1, count + 1):
            name = f"{population}-{number:02d}"
            genotype = {
                locus.name: [
                    locus.first + locus.repeat * int(a)
                    for a in random.choice(ALLELES, 2, p=shares[locus.name])
                ]
                for locus in LOCI
            }
            if name == FAR_ALLELE:
                genotype["Ex01"] = genotype["Ex01"][:1] * 2
            _add(project, name, genotype, random, population)
            if name == REPEATED:
                _add(project, f"{name}-rep2", genotype, random, population)
                project.samples[f"{name}-rep2"].repeat_of = name
    _add(project, NO_DNA, {}, random)
    project.samples[NO_DNA].kind = BLANK
    project.markers = [
        MarkerConfig(
            marker=locus.name,
            channel=locus.dye,
            repeat_unit=locus.repeat,
            bins=(locus.first - 6, locus.first + ALLELES * locus.repeat + 6),
        )
        for locus in LOCI
    ]
    # Wide enough for the peak that does not belong to it.
    project.markers[0].bins = (100, 198)
    project.call_all()
    return project


def _add(
    project: Project,
    name: str,
    genotype: Genotype,
    random: np.random.Generator,
    population: str = "",
) -> None:
    channels = {
        dye: random.normal(0, NOISE, len(SIZES))
        for dye in ("6-FAM", "VIC", "NED", "PET", STANDARD_DYE)
    }
    for length in STANDARDS[GS500]:
        channels[STANDARD_DYE] += _peak(length, 1_500)
    brightness = 0.03 if name == FAILED else random.uniform(0.6, 1.8)
    for locus in LOCI:
        signal = channels[locus.dye]
        for allele in genotype.get(locus.name, []):
            size = allele + random.normal(0, 0.06)
            height = 6_000 * brightness * random.uniform(0.7, 1)
            stutter = locus.stutter * random.uniform(0.85, 1.15)
            signal += _peak(size, height)
            signal += _peak(size - locus.repeat, height * stutter)
            if name == SPLIT and locus.name == "Ex04":
                signal += _peak(size - 1, height * 0.6)
    if name == FAR_ALLELE:
        channels["6-FAM"] += _peak(187, 7_000)
    trace = Trace(name, SIZES, channels)
    limit = project.config.instrument_saturation_value
    trace.sizing = sizing_in_file(standard_peaks(channels, limit), SIZES, GS500)
    metadata = {"Sample Name": name}
    if population:
        metadata["Population"] = population
    project.samples[name] = Sample(name, f"{name}.fsa", trace=trace, metadata=metadata)


def _peak(size: float, height: float) -> NDArray[np.float64]:
    return height * np.exp(-((SIZES - size) ** 2) / (2 * PEAK_SD**2))

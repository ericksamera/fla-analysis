"""Samples with the same genotype, and what the Results page says about them."""

from itertools import product

import numpy as np
import pytest
from helpers import button, open_page, project_in
from test_results import texts

from fla_pipeline.analysis.matches import (
    chance_for_siblings,
    chance_of_match,
    find_matches,
)
from fla_pipeline.example import example_project
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.project import Project


def calls_of(genotypes: dict[str, list[list[int]]]) -> list[Call]:
    return [
        Call(name, name, "", f"M{i}", GenotypeResult(marker=f"M{i}", alleles=alleles))
        for name, row in genotypes.items()
        for i, alleles in enumerate(row)
    ]


def plate(samples: int = 20, markers: int = 8) -> dict[str, list[list[int]]]:
    random = np.random.default_rng(3)
    alleles = 100 + 2 * random.integers(0, 8, (samples, markers, 2))
    return {f"s{i}": np.sort(row).tolist() for i, row in enumerate(alleles)}


def test_chances_are_those_of_all_possible_pairs() -> None:
    shares = np.array([0.5, 0.3, 0.2])
    genotypes: dict[tuple[int, ...], float] = {}
    siblings = 0.0
    alleles = list(product(range(3), repeat=2))
    for a, b in alleles:
        key = tuple(sorted((a, b)))
        genotypes[key] = genotypes.get(key, 0) + shares[a] * shares[b]
    assert chance_of_match(shares) == pytest.approx(
        sum(p * p for p in genotypes.values())
    )
    for (a, b), (c, d) in product(alleles, repeat=2):  # two parents
        likely = shares[[a, b, c, d]].prod()
        children = [tuple(sorted(pair)) for pair in product((a, b), (c, d))]
        siblings += likely * sum(x == y for x, y in product(children, repeat=2)) / 16
    assert chance_for_siblings(shares) == pytest.approx(siblings)


def test_the_same_genotype_and_one_allele_apart() -> None:
    genotypes = plate()
    assert not find_matches(calls_of(genotypes)).same
    genotypes["copy"] = [list(g) for g in genotypes["s4"]]
    genotypes["copy"][0] = []  # a marker that failed says nothing
    genotypes["close"] = [list(g) for g in genotypes["s7"]]
    genotypes["close"][2] = sorted([genotypes["s7"][2][0], 150])

    found = find_matches(calls_of(genotypes))
    assert found.same == [["s4", "copy"]]
    (near,) = found.near
    assert near.samples == ("s7", "close") and near.marker == "M2"
    assert near.genotypes == (genotypes["s7"][2], genotypes["close"][2])
    assert found.siblings and found.unrelated < 1e-8 < found.siblings < 0.01


def test_gaps_do_not_join_samples_that_differ() -> None:
    genotypes = plate(markers=12)
    first = genotypes["s0"]
    genotypes["gap"] = [[], *first[1:]]
    genotypes["other"] = [[190, 190], *first[1:]]
    assert find_matches(calls_of(genotypes)).same == [["s0", "gap"]]


def test_matches_that_chance_explains_are_not_shown() -> None:
    few = {name: row[:1] for name, row in plate(60).items()}
    found = find_matches(calls_of(few))
    assert not found.same and not found.near
    assert not find_matches([]).same


def test_haploid_samples() -> None:
    genotypes = {n: [g[:1] for g in row] for n, row in plate(markers=12).items()}
    genotypes["copy"] = genotypes["s1"]
    found = find_matches(calls_of(genotypes))
    assert found.same == [["s1", "copy"]] and found.siblings is None


def swapped() -> Project:
    """The example, in which one sample of South is really one of North."""
    project = example_project()
    project.samples["South-08"].trace = project.samples["North-07"].trace
    project.call_all()
    return project


def test_results_offer_the_matches_and_open_them_together() -> None:
    app = open_page("results", project=example_project())
    assert "Same genotype" not in texts(app)  # repeats are known, so not listed

    app = open_page("results", project=swapped())
    assert "Same genotype" in texts(app) and "Swapped tube?" in texts(app)
    button(app, "North-07, South-08").click().run()
    assert not app.exception
    assert app.session_state["view_gallery"] == project_in(app).markers[0].marker
    assert app.session_state["gallery_pick"]["samples"] == ["North-07", "South-08"]

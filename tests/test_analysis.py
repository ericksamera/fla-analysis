"""Statistics between and within populations. Reference numbers are from R."""

import itertools
import unittest
from collections import Counter

import numpy as np
import pandas as pd
import pytest
from reference import MARKERS, reference_calls

from fla_pipeline.analysis.allele_counts import count_alleles
from fla_pipeline.analysis.distance import (
    bruvo,
    perform_pcoa,
    population_distances,
    sample_distances,
    shared_alleles,
)
from fla_pipeline.analysis.diversity import diversity, heterozygosity
from fla_pipeline.analysis.fst_analysis import fst
from fla_pipeline.analysis.hwe_analysis import exact_p, holm, hwe_tests
from fla_pipeline.config import DistanceConfig, MarkerConfig
from fla_pipeline.export import EXPORTERS
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult

POPULATIONS = ["Coast", "Island", "North", "River"]


def call(sample: str, alleles: list[int], population: str = "P1") -> Call:
    return Call(sample, sample, population, "M1", GenotypeResult("M1", alleles))


def marker(name: str = "M1") -> MarkerConfig:
    return MarkerConfig(marker=name, channel="FAM", repeat_unit=2, bins=(100, 120))


# --- Against R ---


def test_heterozygosity_matches_hierfstat() -> None:
    found, expected = zip(*map(heterozygosity, count_alleles(reference_calls())))

    np.testing.assert_allclose(found[0], [0.75, 0.5, 0.66666667, 0.6])
    np.testing.assert_allclose(
        expected,
        [
            [0.70833333, 0.70833333, 0.68333333, 0.72500000],
            [0.79166667, 0.45833333, 0.71666667, 0.70833333],
            [0.66666667, 0.45833333, 0.65000000, 0.62500000],
        ],
        rtol=1e-7,
    )


def test_diversity_matches_hierfstat() -> None:
    result = diversity(reference_calls())
    table = result.table

    assert list(table.index) == POPULATIONS
    assert table["Samples"].tolist() == [4, 4, 6, 5]
    assert result.richness_copies == 8
    np.testing.assert_allclose(
        table["Inbreeding (FIS)"],
        [0.076923078, 0.076923071, 0.056910566, 0.174089067],
        atol=1e-7,
    )
    np.testing.assert_allclose(
        table["Allelic richness"],
        [
            3.0,
            3.0,
            float(np.mean([2.9090909, 2.9797980, 2.8])),
            float(np.mean([3.6, 3, 2.9555556])),
        ],
        atol=1e-7,
    )
    assert table["Alleles found only here"].tolist() == [0, 0, 0, 0]


def test_fst_matches_hierfstat() -> None:
    markers = count_alleles(reference_calls())

    assert [fst([m]) for m in markers] == pytest.approx(
        [0.21009238, 0.19784991, 0.26078915], abs=1e-8
    )
    assert fst(markers) == pytest.approx(0.22234549, abs=1e-8)


@pytest.mark.parametrize(
    ("metric", "expected"),
    [
        # Coast-Island, Coast-North, Coast-River, Island-North, ...
        (
            "nei_1972",
            [1.56044771, 0.23305737, 1.03062157, 2.4479671, 1.1678704, 0.78807374],
        ),
        (
            "nei_1983",
            [0.65153829, 0.23721827, 0.54633036, 0.81135749, 0.51968246, 0.42728523],
        ),
        # R gives -0.0006 for Coast and North, which is no difference.
        ("fst", [0.30268199, 0, 0.18141465, 0.35643109, 0.28112373, 0.16899468]),
    ],
)
def test_population_distances_match_r(metric: str, expected: list[float]) -> None:
    matrix = population_distances(reference_calls(), metric).matrix

    assert list(matrix.index) == POPULATIONS
    np.testing.assert_allclose(matrix, matrix.T)
    np.testing.assert_allclose(
        matrix.to_numpy()[np.triu_indices(4, 1)], expected, atol=1e-7
    )


def test_alleles_found_only_in_one_population() -> None:
    calls = [call("a", [1, 2], "P1"), call("b", [2, 3], "P2"), call("c", [3, 4], "P2")]
    assert diversity(calls).table["Alleles found only here"].tolist() == [1, 2]


# --- Hardy-Weinberg ---


def pairings(copies: tuple[int, ...]) -> list[tuple[tuple[int, int], ...]]:
    """Every way to pair up allele copies. By chance, each is as likely."""
    if not copies:
        return [()]
    first, rest = copies[0], copies[1:]
    return [
        ((min(first, other), max(first, other)), *pairs)
        for i, other in enumerate(rest)
        for pairs in pairings(rest[:i] + rest[i + 1 :])
    ]


@pytest.mark.parametrize(
    "genotypes",
    [
        [[98, 98], [98, 98], [100, 100], [100, 100], [98, 100], [100, 100]],
        [[1, 1], [2, 2], [3, 3], [1, 2], [3, 3], [1, 3]],
        [[1, 1], [2, 2], [3, 3], [4, 4], [4, 4], [1, 1]],
        [[1, 2], [3, 4], [1, 3], [2, 4], [1, 4]],
    ],
)
def test_exact_test_agrees_with_listing_every_outcome(
    genotypes: list[list[int]],
) -> None:
    outcomes = Counter(
        tuple(sorted(pairs)) for pairs in pairings(tuple(itertools.chain(*genotypes)))
    )
    observed = outcomes[tuple(sorted((min(g), max(g)) for g in genotypes))]
    expected = sum(n for n in outcomes.values() if n <= observed) / outcomes.total()

    assert exact_p(genotypes, 100_000) == pytest.approx(expected, abs=0.035)


def test_hwe_tests_each_population_by_itself() -> None:
    # Fine in each population, but pooled there would be no heterozygotes at all.
    calls = [call(f"a{i}", [98, 98], "P1") for i in range(20)]
    calls += [call(f"b{i}", [100, 100], "P2") for i in range(20)]
    assert [t.p_value for t in hwe_tests(calls)] == [None, None]

    calls = [call(f"a{i}", [98 + i % 2 * 2] * 2, "P1") for i in range(20)]
    (test,) = hwe_tests([*calls, call("failed", []), call("haploid", [98])])
    assert test.samples == 20
    assert test.p_value is not None and test.p_value < 0.0001


def test_same_calls_always_give_the_same_p_values() -> None:
    assert hwe_tests(reference_calls()) == hwe_tests(reference_calls())


def test_holm_correction() -> None:
    assert holm({"a": 0.01, "b": 0.04, "c": 0.03}) == pytest.approx(
        {"a": 0.03, "c": 0.06, "b": 0.06}
    )


# --- Too little data ---


def test_one_population_or_no_calls_have_no_fst() -> None:
    assert fst(count_alleles([call("S1", [])])) is None
    assert fst(count_alleles([call("S1", [98, 98]), call("S2", [98, 100])])) is None
    assert diversity([call("S1", [])]).table.empty
    assert population_distances([call("S1", [])], "nei_1983").names == []


def test_marker_missing_in_a_population_is_left_out_for_it() -> None:
    calls = [
        c
        for c in reference_calls()
        if not (c.population == "River" and c.marker == "M2")
    ]
    without = [c for c in calls if c.marker != "M2"]
    for metric in ("nei_1983", "nei_1972", "fst"):
        partly = population_distances(calls, metric).matrix
        never = population_distances(without, metric).matrix
        full = population_distances(reference_calls(), metric).matrix
        np.testing.assert_allclose(partly["River"], never["River"])
        assert partly.at["North", "Island"] == full.at["North", "Island"]
    assert np.isfinite(diversity(calls).table.to_numpy(dtype=float)).all()


def test_haploid_samples_have_distances_but_no_heterozygosity() -> None:
    calls = [call("a", [98], "P1"), call("b", [100], "P2"), call("c", [98], "P2")]

    assert population_distances(calls, "nei_1983").matrix.at[
        "P1", "P2"
    ] == pytest.approx(1 - 0.5**0.5)
    assert diversity(calls).table["Heterozygotes, expected"].isna().all()
    assert hwe_tests(calls) == []


# --- Distances between samples ---


def test_bruvo() -> None:
    assert bruvo([100, 102], [102, 104], 2) == 0.375
    # Alleles with odd sizes are treated like the others.
    for first in (100, 101, 103):
        assert bruvo([first] * 2, [first + 2] * 2, 2) == 0.5
    # One allele against two: the one that is there counts twice.
    assert bruvo([100], [100, 102], 2) == 0.25


def test_shared_alleles() -> None:
    assert shared_alleles([100, 102], [102, 100]) == 0
    assert shared_alleles([100, 100], [100, 102]) == 0.5
    assert shared_alleles([100, 100], [102, 104]) == 1


def test_sample_distances_average_the_markers_both_samples_have() -> None:
    config = DistanceConfig(metric="shared_alleles")
    markers = [marker(name) for name in MARKERS]
    distances = sample_distances(reference_calls(), markers, config)
    matrix = distances.matrix

    assert distances.markers == MARKERS
    assert matrix.at["n1", "n2"] == pytest.approx((0.5 + 0.5 + 0.5) / 3)
    assert matrix.at["n1", "n4"] == pytest.approx((0.5 + 0.5) / 2)  # no M3
    np.testing.assert_allclose(np.diag(matrix), 0)
    only_first = distances.weighted(np.array([1.0, 0, 0]))
    assert only_first[0, 1] == distances.matrix.iloc[0, 1] or only_first.max() == 1


def test_samples_without_a_marker_in_common_are_far_apart() -> None:
    other = Call("b", "b", "P1", "M2", GenotypeResult("M2", [100, 100]))
    config = DistanceConfig(min_sample_count=1)
    markers = [marker("M1"), marker("M2")]

    matrix = sample_distances([call("a", [100, 100]), other], markers, config).matrix
    assert matrix.to_numpy().tolist() == [[0, 1], [1, 0]]


def test_marker_and_confidence_limits() -> None:
    calls = [call("a", [100, 102]), call("b", [100, 102])]
    calls[1].result.confidence = 0.1

    def used(**settings: float) -> tuple[list[str], list[str]]:
        config = DistanceConfig.model_validate(settings)
        distances = sample_distances(calls, [marker()], config)
        return distances.names, distances.markers

    assert used() == (["a"], [])  # one sample is too few for this marker
    assert used(min_sample_count=1) == (["a"], ["M1"])
    assert used(min_confidence=0.0) == (["a", "b"], ["M1"])


def test_old_distance_names_still_open() -> None:
    assert DistanceConfig.model_validate({"metric": "nei"}).metric == "shared_alleles"
    assert DistanceConfig.model_validate({"metric": "jost_d"}).metric == "bruvo"
    old = {"metric": "bruvo", "debug_mode": True}
    assert DistanceConfig.model_validate(old).metric == "bruvo"


class PcoaTests(unittest.TestCase):
    def test_identical_samples_have_finite_fixed_shape_pcoa(self) -> None:
        coords, explained = perform_pcoa(pd.DataFrame(np.zeros((2, 2))))

        self.assertEqual(coords.shape, (2, 2))
        np.testing.assert_array_equal(coords, np.zeros((2, 2)))
        np.testing.assert_array_equal(explained, np.zeros(2))

    def test_rank_one_pcoa_pads_missing_axis(self) -> None:
        coords, explained = perform_pcoa(pd.DataFrame([[0.0, 1.0], [1.0, 0.0]]))

        self.assertEqual(coords.shape, (2, 2))
        np.testing.assert_allclose(np.linalg.norm(coords[0] - coords[1]), 1.0)
        np.testing.assert_array_equal(coords[:, 1], np.zeros(2))
        np.testing.assert_allclose(explained, [1.0, 0.0])

    def test_shares_match_r(self) -> None:
        # cmdscale(d, eig = TRUE): 2.92705098, 1.25, 0, -0.42705098. The last is negative
        # because no triangle has these sides.
        distances = pd.DataFrame(
            [[0, 1, 2, 2], [1, 0, 1, 2], [2, 1, 0, 1], [2, 2, 1, 0]], dtype=float
        )
        _, explained = perform_pcoa(distances)

        np.testing.assert_allclose(explained, [0.700745812, 0.299254188])


# --- Exports ---


class ExportTests(unittest.TestCase):
    def test_genalex_layouts(self) -> None:
        diploid = [call("S1", [98, 100], "P2"), call("S2", [], "P1")]
        haploid = [call("S1", [98], "P2"), call("S2", [], "P1")]

        export = EXPORTERS["GenAlEx"].export
        self.assertEqual(
            export(diploid).splitlines(),
            [
                "1,2,2,1,1",
                "GenAlEx Codominant Export,,,P1,P2",
                "Sample Name,Pop,M1,",
                "S2,P1,0,0",
                "S1,P2,98,100",
            ],
        )
        self.assertEqual(
            export(haploid).splitlines()[2:],
            ["Sample Name,Pop,M1", "S2,P1,0", "S1,P2,98"],
        )

    def test_structure_has_a_line_for_each_copy(self) -> None:
        calls = [call("Tree 1", [98, 100], "P2"), call("S2", [], "P1")]

        self.assertEqual(
            EXPORTERS["STRUCTURE"].export(calls).splitlines(),
            ["M1", "S2\t1\t-9", "S2\t1\t-9", "Tree_1\t2\t98", "Tree_1\t2\t100"],
        )

    def test_genepop_has_three_digits_for_each_copy(self) -> None:
        calls = [call("a, b", [98, 100], "P2"), call("S2", [], "P1")]

        self.assertEqual(
            EXPORTERS["Genepop"].export(calls).splitlines(),
            ["FLAre export", "M1", "Pop", "S2 , 000000", "Pop", "a_b , 098100"],
        )
        # Sizes with four digits don't fit, so alleles are numbered.
        self.assertIn(
            "S1 , 001002", EXPORTERS["Genepop"].export([call("S1", [998, 1002])])
        )

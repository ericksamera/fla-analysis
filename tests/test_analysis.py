import unittest

import numpy as np
import pandas as pd

from fla_pipeline.analysis.distance import DistanceCalculator
from fla_pipeline.analysis.fst_analysis import calculate_fst_per_marker
from fla_pipeline.analysis.hwe_analysis import compute_hwe_stats
from fla_pipeline.analysis.metrics.bruvo import BruvoDistanceMetric
from fla_pipeline.analysis.metrics.nei import NeiDistanceMetric
from fla_pipeline.config import DistanceConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.export.tables import build_genotype_results_df
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample


class AnalysisRegressionTests(unittest.TestCase):
    def setUp(self) -> None:
        self.marker = MarkerConfig(
            marker="M1", channel="FAM", repeat_unit=2, bins=(100, 120)
        )
        self.genotype = GenotypeResult(marker="M1", alleles=[100, 102])

    def test_single_sample_distance_does_not_index_second_sample(self) -> None:
        calculator = DistanceCalculator(
            {"S1": {"M1": self.genotype}}, {"M1": self.marker}
        )

        matrix = calculator.compute_matrix(DistanceConfig(min_sample_count=1))

        self.assertEqual(matrix.at["S1", "S1"], 0.0)
        self.assertEqual(calculator.get_included_markers(), ["M1"])

    def test_unconfigured_marker_is_excluded(self) -> None:
        calculator = DistanceCalculator(
            {"S1": {"M1": self.genotype}, "S2": {"M1": self.genotype}}, {}
        )

        matrix = calculator.compute_matrix(DistanceConfig())

        self.assertEqual(matrix.at["S1", "S2"], 1.0)
        self.assertEqual(calculator.get_included_markers(), [])

    def test_identical_samples_have_finite_fixed_shape_pcoa(self) -> None:
        calculator = DistanceCalculator({}, {})

        coords, explained = calculator.perform_pcoa(pd.DataFrame(np.zeros((2, 2))))

        self.assertEqual(coords.shape, (2, 2))
        np.testing.assert_array_equal(coords, np.zeros((2, 2)))
        np.testing.assert_array_equal(explained, np.zeros(2))

    def test_rank_one_pcoa_pads_missing_axis(self) -> None:
        calculator = DistanceCalculator({}, {})

        coords, explained = calculator.perform_pcoa(
            pd.DataFrame([[0.0, 1.0], [1.0, 0.0]])
        )

        self.assertEqual(coords.shape, (2, 2))
        np.testing.assert_allclose(np.linalg.norm(coords[0] - coords[1]), 1.0)
        np.testing.assert_array_equal(coords[:, 1], np.zeros(2))
        np.testing.assert_allclose(explained, [1.0, 0.0])

    def test_numeric_alleles_work_for_both_distance_metrics(self) -> None:
        other = GenotypeResult(marker="M1", alleles=[102, 104])

        self.assertEqual(
            BruvoDistanceMetric().compute(self.genotype, other, self.marker), 0.375
        )
        nei_distance = NeiDistanceMetric().compute(self.genotype, other, self.marker)
        assert nei_distance is not None
        self.assertAlmostEqual(nei_distance, float(np.log(2)))

    def test_bruvo_treats_odd_sized_alleles_like_even_ones(self) -> None:
        def distance(a: int, b: int) -> float | None:
            return BruvoDistanceMetric().compute(
                GenotypeResult("M1", [a, a]), GenotypeResult("M1", [b, b]), self.marker
            )

        self.assertEqual(distance(100, 102), 0.5)
        self.assertEqual(distance(101, 103), 0.5)
        self.assertEqual(distance(103, 105), 0.5)

    def test_hwe_ignores_missing_calls_and_sorts_alleles_by_name_safely(self) -> None:
        genotypes = ["98/98"] * 30 + ["98/100"] * 40 + ["100/100"] * 30 + ["", "98"]
        table = pd.DataFrame({"Marker": "M1", "Genotype": genotypes})

        (result,) = compute_hwe_stats(table, {"M1": self.marker})

        self.assertTrue(result["hwe_tested"])
        # Chi-square of 4 with one degree of freedom.
        self.assertAlmostEqual(result["p_value"], 0.0455)

    def test_sample_without_calls_has_zero_distance_to_itself(self) -> None:
        failed = GenotypeResult.no_call("M1", "probabilistic", "No peaks")
        calculator = DistanceCalculator(
            {"S1": {"M1": self.genotype}, "S2": {"M1": failed}}, {"M1": self.marker}
        )

        matrix = calculator.compute_matrix(DistanceConfig(min_sample_count=1))

        self.assertEqual(matrix.at["S2", "S2"], 0.0)
        self.assertEqual(matrix.at["S1", "S2"], 1.0)

    def test_disabled_confidence_filter_counts_low_confidence_samples(self) -> None:
        low_confidence = GenotypeResult(marker="M1", alleles=[100, 102], confidence=0.1)
        calculator = DistanceCalculator(
            {"S1": {"M1": low_confidence}, "S2": {"M1": low_confidence}},
            {"M1": self.marker},
        )

        filtered = calculator.compute_matrix(DistanceConfig())
        unfiltered = calculator.compute_matrix(
            DistanceConfig(confidence_filter_enabled=False)
        )

        self.assertEqual(filtered.at["S1", "S2"], 1.0)
        self.assertEqual(unfiltered.at["S1", "S2"], 0.0)

    def test_disabled_marker_exclusion_ignores_sample_count_threshold(self) -> None:
        calculator = DistanceCalculator(
            {"S1": {"M1": self.genotype}}, {"M1": self.marker}
        )

        matrix = calculator.compute_matrix(
            DistanceConfig(min_sample_count=2, marker_exclusion_enabled=False)
        )

        self.assertEqual(matrix.at["S1", "S1"], 0.0)
        self.assertEqual(calculator.get_included_markers(), ["M1"])

    def test_samples_without_genotypes_produce_empty_table_with_columns(self) -> None:
        sample = Sample(sample_id="S1", file_path="S1.fsa")

        table = build_genotype_results_df({sample.sample_id: sample})

        self.assertTrue(table.empty)
        self.assertIn("Marker", table.columns)
        self.assertIn("sample_uid", table.columns)

    def test_fst_without_callable_genotypes_produces_empty_table(self) -> None:
        table = pd.DataFrame([{"Marker": "M1", "_Pop": "P1", "Genotype": ""}])

        fst = calculate_fst_per_marker(table)

        self.assertTrue(fst.empty)
        self.assertEqual(list(fst.columns), ["Marker", "FST", "HT", "HS"])


if __name__ == "__main__":
    unittest.main()

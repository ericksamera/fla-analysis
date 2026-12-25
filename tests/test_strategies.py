import numpy as np
import pytest

from fla_pipeline.calling.callers import get_diploid_caller
from fla_pipeline.calling.evaluator import GenotypeEvaluator
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.pipeline import process_samples


@pytest.mark.parametrize(
    "strategy, expected",
    [
        ("probabilistic", [100, 100]),
        ("strict_stutter", [100, 100]),
        ("lenient_ratio", [100, 100]),
        ("haploid", [100]),
    ],
)
def test_all_strategies_accept_pipeline_call_signature(
    strategy: str, expected: list[int]
) -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    caller = get_diploid_caller(strategy)

    result = caller.call_genotype(
        [Peak(position=100.0, intensity=2_000.0)],
        marker,
        GlobalConfig(),
        max_liz_intensity=500.0,
    )

    assert result.alleles == expected


def test_lenient_caller_uses_marker_override_from_merged_config() -> None:
    marker = MarkerConfig(
        marker="M",
        channel="VIC",
        repeat_unit=2,
        bins=(100, 120),
        overrides={"relative_peak_threshold": 0.6},
    )
    config = GlobalConfig(**marker.merged_with_global(GlobalConfig()))
    peaks = [
        Peak(position=100.0, intensity=2_000.0),
        Peak(position=110.0, intensity=1_000.0),
    ]

    result = get_diploid_caller("lenient_ratio").call_genotype(peaks, marker, config)

    assert result.alleles == [100, 100]


def test_evaluator_candidate_pairs_do_not_share_qc_penalties() -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    config = GlobalConfig()
    peaks = [
        Peak(position=100.0, intensity=5_000.0),
        Peak(position=102.0, intensity=1_200.0),
        Peak(position=111.0, intensity=3_000.0),
    ]
    reused = GenotypeEvaluator(config, marker)
    reused.evaluate_pair(peaks[0], peaks[1], peaks)
    actual = reused.evaluate_pair(peaks[0], peaks[2], peaks)
    expected = GenotypeEvaluator(config, marker).evaluate_pair(
        peaks[0], peaks[2], peaks
    )

    assert actual.confidence == expected.confidence
    assert actual.qc_flags == expected.qc_flags


def test_pipeline_reuses_trace_data_with_empty_peaks() -> None:
    sample = Sample(sample_id="S", file_path="no-longer-present.fsa")
    sample.trace = Trace(
        name="S",
        smap=np.array([], dtype=float),
        channels={},
    )
    sample.peaks = {}
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))

    process_samples([sample], GlobalConfig(), [marker])

    assert sample.marker_results is not None
    assert sample.marker_results["M"].alleles == []
    assert sample.peaks == {}


def test_pipeline_redetects_cached_traces_when_threshold_changes() -> None:
    trace = np.zeros(15, dtype=float)
    trace[8] = 1_500.0
    sample = Sample(
        sample_id="S",
        file_path="no-longer-present.fsa",
        trace=Trace(
            name="S",
            smap=np.arange(15, dtype=float),
            channels={"VIC": trace},
        ),
        peaks=None,
    )
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(6, 12))

    process_samples(
        [sample], GlobalConfig(min_peak_height=2_000, min_peak_position=0), [marker]
    )
    assert sample.marker_results is not None
    assert sample.marker_results["M"].alleles == []

    process_samples(
        [sample], GlobalConfig(min_peak_height=1_000, min_peak_position=0), [marker]
    )
    assert sample.marker_results["M"].alleles == [8, 8]
    assert sample.peaks is not None
    assert [peak.intensity for peak in sample.peaks["VIC"]] == [1_500.0]


@pytest.mark.parametrize(
    "heights, alleles, reviewed",
    [
        ({100: 10_000, 98: 4_000}, [100, 100], False),
        ({100: 10_000, 98: 7_000}, [100, 100], True),
        ({100: 10_000, 98: 9_500}, [98, 100], False),
        ({100: 10_000, 98: 4_000, 110: 8_000}, [100, 110], False),
        ({100: 10_000, 110: 9_500, 120: 9_000}, [], True),
    ],
)
def test_probabilistic_caller_handles_stutter_and_extra_peaks(
    heights: dict[int, int], alleles: list[int], reviewed: bool
) -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(90, 130))
    peaks = [Peak(float(size), float(height)) for size, height in heights.items()]

    result = get_diploid_caller("probabilistic").call_genotype(
        peaks, marker, GlobalConfig()
    )

    assert result.alleles == alleles
    assert (result.confidence < 0.8) is reviewed


@pytest.mark.parametrize(
    "strategy", ["probabilistic", "strict_stutter", "lenient_ratio", "haploid"]
)
def test_failed_calls_have_no_confidence(strategy: str) -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    result = get_diploid_caller(strategy).call_genotype([], marker, GlobalConfig())
    assert (result.alleles, result.confidence, result.is_valid) == ([], 0.0, False)

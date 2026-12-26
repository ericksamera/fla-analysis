import numpy as np
import pytest

from fla_pipeline.calling.callers import call_genotype
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.pipeline import process_samples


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
def test_a_diploid_call_handles_stutter_and_extra_peaks(
    heights: dict[int, int], alleles: list[int], reviewed: bool
) -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(90, 130))
    peaks = [Peak(float(size), float(height)) for size, height in heights.items()]

    result = call_genotype(peaks, marker)

    assert result.alleles == alleles
    assert (result.confidence < 0.8) is reviewed


@pytest.mark.parametrize("ploidy, expected", [(1, [100]), (2, [100, 100])])
def test_one_peak_or_none(ploidy: int, expected: list[int]) -> None:
    marker = MarkerConfig(marker="M", channel="VIC", repeat_unit=2, bins=(100, 120))
    assert call_genotype([Peak(100.0, 2_000.0)], marker, ploidy).alleles == expected
    result = call_genotype([], marker, ploidy)
    assert (result.alleles, result.confidence, result.is_valid) == ([], 0.0, False)

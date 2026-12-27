import json

import numpy as np
import pytest
from pydantic import ValidationError

from fla_pipeline.config import DistanceConfig, MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import SPIKE, Peak, RemovedPeak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project


def test_legacy_numeric_alleles_are_normalized_without_truncation() -> None:
    genotype = GenotypeResult.from_dict({"marker": "M1", "alleles": ["100", 104.0]})
    assert genotype.alleles == [100, 104]
    assert all(type(allele) is int for allele in genotype.alleles)
    with pytest.raises(ValueError, match="integer"):
        GenotypeResult.from_dict({"marker": "M1", "alleles": [100.5]})
    with pytest.raises(ValueError, match="integer"):
        GenotypeResult.from_dict({"marker": "M1", "alleles": [True]})


def test_peak_metadata_survives_json_round_trip() -> None:
    peak = Peak(100.0, 35000.0, True, "fitted", 0.75)
    assert Peak.from_dict(json.loads(json.dumps(peak.to_dict()))) == peak
    legacy = Peak.from_dict({"position": 100, "intensity": 2000, "note": None})
    assert legacy.note == ""
    assert legacy.width == 0.0


def test_sample_round_trip_restores_arrays_models_and_suppressed_tuples() -> None:
    sample = Sample(
        sample_id="sample",
        file_path="sample.fsa",
        trace=Trace(
            name="sample",
            smap=np.array([100.0, 101.0]),
            channels={"6-FAM": np.array([2000.0, 0.0])},
        ),
        peaks={"6-FAM": [Peak(100.0, 2000.0, width=0.5)]},
        suppressed_peaks={"VIC": [RemovedPeak(100.0, 200.0, SPIKE)]},
        marker_results={"M1": GenotypeResult("M1", [100, 100])},
    )
    restored = Sample.from_dict(json.loads(json.dumps(sample.to_dict())))
    assert restored.sample_uid == sample.sample_uid
    assert restored.peaks == sample.peaks
    assert restored.marker_results == sample.marker_results
    assert restored.suppressed_peaks == sample.suppressed_peaks
    assert restored.trace is not None
    assert sample.trace is not None
    np.testing.assert_array_equal(restored.trace.smap, sample.trace.smap)
    np.testing.assert_array_equal(
        restored.trace.channels["6-FAM"],
        sample.trace.channels["6-FAM"],
    )


def test_null_optional_sample_containers_can_be_loaded() -> None:
    sample = Sample.from_dict(
        {
            "sample_id": "sample",
            "file_path": "sample.fsa",
            "peaks": None,
            "marker_results": None,
            "suppressed_peaks": None,
        }
    )
    assert sample.peaks is None
    assert sample.marker_results is None
    assert sample.suppressed_peaks == {}
    serialized = sample.to_dict()
    assert serialized["peaks"] is None
    assert serialized["marker_results"] is None
    restored = Sample.from_dict(json.loads(json.dumps(serialized)))
    assert restored.peaks is None
    assert restored.marker_results is None


def test_distance_settings_survive_a_project_round_trip() -> None:
    distance = DistanceConfig(metric="bruvo", min_confidence=0.6)
    saved = Project(distance_config=distance).to_json()
    assert Project.from_dict(json.loads(saved)).distance_config == distance


def test_legacy_distance_settings_remain_loadable() -> None:
    config = DistanceConfig.model_validate(
        {
            "metric": "allele_match",
            # Removed settings must not stop an old project from opening.
            "imputation_strategy": "mode",
            "impute_missing": True,
            "confidence_filter_enabled": True,
        }
    )
    assert config.metric == "shared_alleles"


def test_marker_repeat_is_optional_only_without_binning() -> None:
    marker = MarkerConfig(
        marker="M1", channel="6-FAM", bins=(100, 120), binning_enabled=False
    )
    assert marker.repeat_unit is None
    with pytest.raises(ValidationError, match="repeat_unit"):
        MarkerConfig(marker="M1", channel="6-FAM", bins=(100, 120))
    with pytest.raises(ValidationError, match="greater than 0"):
        MarkerConfig(marker="M1", channel="6-FAM", bins=(100, 120), repeat_unit=0)
    with pytest.raises(ValidationError, match="ascending"):
        MarkerConfig(marker="M1", channel="6-FAM", bins=(120, 100), repeat_unit=4)


def test_a_cut_trace_leaves_out_scans_without_a_size() -> None:
    sizes = np.array([0.0, np.nan, 99.0, 100.0, 99.5, 101.0, 102.0, 0.0])
    trace = Trace("t", sizes, {"VIC": np.arange(8.0), "NED": np.arange(3.0)})
    found, signal = trace.cut("VIC", 99.5, 101.5)
    assert (found.tolist(), signal.tolist()) == ([100.0, 101.0], [3.0, 5.0])
    assert trace.cut("VIC")[0].tolist() == [99.0, 100.0, 101.0, 102.0]
    # A dye that is not there, or does not belong to these sizes.
    assert not len(trace.cut("PET")[0]) and not len(trace.cut("NED")[0])

import json

import numpy as np
import pytest
from pydantic import ValidationError

from fla_pipeline.analysis.config import DistanceConfig as AnalysisDistanceConfig
from fla_pipeline.config import DistanceConfig, GlobalConfig, MarkerConfig
from fla_pipeline.config.session_config import SessionConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from run_pipeline import sanitize_for_json


def test_legacy_numeric_alleles_are_normalized_without_truncation() -> None:
    genotype = GenotypeResult.from_dict({"marker": "M1", "alleles": ["100", 104.0]})
    assert genotype.alleles == [100, 104]
    assert all(type(allele) is int for allele in genotype.alleles)
    with pytest.raises(ValueError, match="integer"):
        GenotypeResult.from_dict({"marker": "M1", "alleles": [100.5]})
    with pytest.raises(ValueError, match="integer"):
        GenotypeResult.from_dict({"marker": "M1", "alleles": [True]})


def test_peak_metadata_survives_json_round_trip() -> None:
    peak = Peak(100.0, 35000.0, True, "fitted", 35000.0, 0.75)
    assert Peak.from_dict(json.loads(json.dumps(peak.to_dict()))) == peak
    legacy = Peak.from_dict({"position": 100, "intensity": 2000, "note": None})
    assert legacy.note == ""
    assert legacy.width == 0.0
    assert legacy.corrected_intensity is None


def test_sample_round_trip_restores_arrays_models_and_suppressed_tuples() -> None:
    sample = Sample(
        sample_id="sample",
        file_path="sample.fsa",
        fsa_data={
            "name": "sample",
            "smap": np.array([100.0, 101.0]),
            "channels": {"6-FAM": np.array([2000.0, 0.0])},
        },
        peaks={"6-FAM": [Peak(100.0, 2000.0, width=0.5)]},
        suppressed_peaks={"VIC": [(100.0, 200.0)]},
        marker_results={"M1": GenotypeResult("M1", [100, 100])},
    )
    restored = Sample.from_dict(json.loads(json.dumps(sample.to_dict())))
    assert restored.sample_uid == sample.sample_uid
    assert restored.peaks == sample.peaks
    assert restored.marker_results == sample.marker_results
    assert restored.suppressed_peaks == sample.suppressed_peaks
    assert restored.fsa_data is not None
    assert sample.fsa_data is not None
    np.testing.assert_array_equal(restored.fsa_data["smap"], sample.fsa_data["smap"])
    np.testing.assert_array_equal(
        restored.fsa_data["channels"]["6-FAM"],
        sample.fsa_data["channels"]["6-FAM"],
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


def test_analysis_and_session_share_the_same_distance_config() -> None:
    assert AnalysisDistanceConfig is DistanceConfig
    distance = AnalysisDistanceConfig(
        metric="bruvo", debug_mode=True, min_confidence=0.6
    )
    session = SessionConfig(
        version="test",
        samples=[],
        marker_list=[],
        global_config=GlobalConfig(),
        distance_config=distance,
    )
    restored = SessionConfig.model_validate_json(session.model_dump_json())
    assert restored.distance_config == distance


def test_legacy_distance_settings_remain_loadable() -> None:
    config = DistanceConfig.model_validate(
        {
            "metric": "allele_match",
            "imputation_strategy": "mode",
            "confidence_filter_enabled": False,
            "marker_exclusion_enabled": False,
        }
    )
    assert config.metric == "allele_match"
    assert config.imputation_strategy == "mode"
    assert not config.confidence_filter_enabled
    assert not config.marker_exclusion_enabled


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


def test_cli_serializer_handles_model_properties_and_numpy() -> None:
    genotype = GenotypeResult("M1", [100, 104])
    result = sanitize_for_json(
        {"genotype": genotype, "positions": np.array([1.0, 2.0])}
    )
    assert result == {"genotype": genotype.to_dict(), "positions": [1.0, 2.0]}
    json.dumps(result)

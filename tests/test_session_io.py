from typing import Any
from unittest.mock import patch

import pytest

from fla_pipeline.config.distance_config import DistanceConfig
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from interface.backend import session_io


def test_session_round_trip_restores_models_and_derived_state():
    sample = Sample(
        sample_id="sample_a",
        sample_uid="stable-uid",
        file_path="old-machine/sample_a.fsa",
        metadata={"Sample Name": "A", "Population": "North"},
        marker_results={"M1": GenotypeResult("M1", [100, 104])},
    )
    marker = MarkerConfig(marker="M1", channel="6-FAM", repeat_unit=4, bins=(80, 120))
    config = GlobalConfig(min_peak_height=1500)
    distance = DistanceConfig(metric="nei", debug_mode=True, min_sample_count=3)
    serialized = session_io.serialize_session_cached(
        [sample.to_dict()],
        [marker.model_dump()],
        config.model_dump(),
        distance.model_dump(),
    )
    state: dict[str, Any] = {
        "distance_matrix": "old",
        "distance_debug_log": "old",
        "included_markers": ["old"],
    }
    with patch.object(session_io.st, "session_state", state):
        session_io.deserialize_session(serialized)
        restored = state["samples"]["sample_a"]
        assert restored.sample_uid == "stable-uid"
        assert restored.marker_results["M1"].alleles == [100, 104]
        assert isinstance(state["marker_list"][0], MarkerConfig)
        assert state["config"] == config
        assert state["distance_config"] == distance
        assert state["genotype_results_df"].iloc[0]["sample_uid"] == "stable-uid"
        assert state["uploaded_files"][0]["name"] == "sample_a.fsa"
        assert "distance_matrix" not in state
        assert "distance_debug_log" not in state
        assert "included_markers" not in state
        assert session_io.serialize_session() == serialized


def test_malformed_sample_does_not_partially_replace_session():
    state: dict[str, Any] = {
        "samples": {"original": "untouched"},
        "config": GlobalConfig(),
    }
    original = state.copy()
    with patch.object(session_io.st, "session_state", state):
        with pytest.raises(KeyError):
            session_io.deserialize_session(
                {
                    "version": "2.1.0",
                    "samples": [{"file_path": "missing-sample-id.fsa"}],
                    "marker_list": [],
                    "global_config": {},
                }
            )
    assert state == original


def test_serialization_preserves_config_loaded_as_dict():
    state: dict[str, Any] = {"config": {"min_peak_height": 1700}}
    with patch.object(session_io.st, "session_state", state):
        serialized = session_io.serialize_session()
    assert serialized["global_config"]["min_peak_height"] == 1700


def test_sanitizer_handles_dataclass_dict_property():
    genotype = GenotypeResult("M1", [100, 104])
    assert session_io.sanitize_for_json(genotype) == {
        "_type": "GenotypeResult",
        "data": genotype.to_dict(),
    }
    sample = Sample("sample_a", "sample_a.fsa", marker_results={"M1": genotype})
    sample_data = session_io.sanitize_for_json(sample)["data"]
    restored = Sample.from_dict(sample_data)
    assert restored.marker_results is not None
    assert restored.marker_results["M1"].alleles == [100, 104]

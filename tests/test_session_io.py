import json
from typing import Any
from unittest.mock import patch

import pytest

from fla_pipeline.config import DistanceConfig, GlobalConfig, MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.project_file import session_json
from interface import session


def test_project_round_trip_restores_models_and_clears_derived_state() -> None:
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
    saved = session_json([sample], [marker], config, distance)
    state: dict[str, Any] = {key: "old" for key in session.DERIVED_KEYS}

    with patch.object(session.st, "session_state", state):
        session.load_project(json.loads(saved))

    assert state["samples"] == {"sample_a": sample}
    assert state["config"] == config
    assert state["distance_config"] == distance
    assert not set(session.DERIVED_KEYS) & set(state)
    saved_again = session_json(
        list(state["samples"].values()),
        state["marker_list"],
        state["config"],
        state["distance_config"],
    )
    assert json.loads(saved_again) == json.loads(saved)


def test_malformed_sample_does_not_partially_replace_session() -> None:
    state: dict[str, Any] = {
        "samples": {"original": "untouched"},
        "config": GlobalConfig(),
    }
    original = state.copy()
    broken = {
        "version": "2.1.0",
        "samples": [{"file_path": "missing-sample-id.fsa"}],
        "marker_list": [],
        "global_config": {},
    }
    with patch.object(session.st, "session_state", state):
        with pytest.raises(KeyError):
            session.load_project(broken)
    assert state == original


def test_config_stored_as_dict_is_rebuilt() -> None:
    state: dict[str, Any] = {"config": {"min_peak_height": 1700}}
    with patch.object(session.st, "session_state", state):
        session.normalize_session_state()
    assert state["config"] == GlobalConfig(min_peak_height=1700)

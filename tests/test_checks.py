"""Settings that people edit by hand must fail clearly, never silently."""

import json
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest
from helpers import make_marker, open_page, traced_sample
from pydantic import ValidationError

from fla_pipeline import cli
from fla_pipeline.config import MARKER_LIST, GlobalConfig
from fla_pipeline.config.checks import explain, marker_warnings, project_warnings
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

MARKER = {"marker": "A", "channel": "VIC", "repeat_unit": 2, "bins": [90, 120]}


@pytest.mark.parametrize(
    "setting",
    [
        {"ploidy": -3},
        {"instrument_saturation_value": 0},
        {"min_peak_height": -1},
    ],
)
def test_impossible_settings_are_rejected(setting: dict[str, Any]) -> None:
    with pytest.raises(ValidationError):
        GlobalConfig(**setting)
    config = GlobalConfig()
    with pytest.raises(ValidationError):
        setattr(config, *next(iter(setting.items())))
    assert config == GlobalConfig()


def test_rejected_marker_edit_keeps_the_old_value() -> None:
    marker = make_marker()
    with pytest.raises(ValidationError, match="ascending"):
        marker.bins = (200, 100)
    assert marker.bins == (100, 120)


def test_explanation_names_the_marker_and_the_problem() -> None:
    with pytest.raises(ValidationError) as caught:
        MARKER_LIST.validate_python([MARKER, {**MARKER, "bins": [120, 90]}])
    assert explain(caught.value) == "2 > bins: bins must be in ascending order"


def test_unknown_names_are_reported_but_retired_ones_are_not() -> None:
    markers = [
        {**MARKER, "repeat_unti": 4, "overrides": {"min_peak_hieght": 5}},
        MARKER,
    ]
    assert marker_warnings(markers) == [
        "Marker A: 'repeat_unti' is not a known setting and was ignored.",
        "Marker A: 'min_peak_hieght' is not a known setting and was ignored.",
    ]
    old_project = {
        "global_config": {"intensity_weight": 1.0},
        "distance_config": {"impute_missing": True, "imputation_strategy": None},
        "marker_list": [MARKER],
    }
    assert project_warnings(old_project) == []
    saved = Project(markers=[make_marker()]).to_json()
    assert project_warnings(json.loads(saved)) == []


def test_only_changed_values_of_fixed_settings_are_reported() -> None:
    usual = {"bin_extend": 2, "diploid_strategy": "haploid", "min_peak_height": 1000}
    old = {
        "global_config": usual,
        "distance_config": {"confidence_filter_enabled": True},
        "marker_list": [{**MARKER, "stutter_direction": "both", "overrides": usual}],
    }
    assert project_warnings(old) == []
    changed = {"stutter_ratio_threshold": 0.5, "min_peak_height": 300}
    old["global_config"] = {"bin_extend": 4}
    old["marker_list"] = [{**MARKER, "overrides": changed}]
    first, second, third = project_warnings(old)
    assert first.startswith("Settings: 'bin_extend' was set to 4")
    assert second.startswith("Marker A: 'stutter_ratio_threshold' was set to 0.5")
    assert "300 for this marker only" in third
    # It still opens.
    assert MARKER_LIST.validate_python(old["marker_list"])[0].marker == "A"


def test_notices_stay_until_dismissed() -> None:
    app = open_page("markers", [make_marker()])
    app.session_state["notices"] = ["Marker A: problem"]
    app.run()
    app.run()
    assert "Marker A: problem" in app.warning[0].value
    next(b for b in app.button if b.label == "Dismiss").click().run()
    assert not app.exception
    assert not app.warning


def run_cli(monkeypatch: pytest.MonkeyPatch, *args: object) -> None:
    monkeypatch.setattr(sys, "argv", ["fla-call", *map(str, args)])
    cli.main()


def test_command_line_writes_results(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    fsa, markers, output = (tmp_path / n for n in ("s.fsa", "m.json", "out.json"))
    fsa.touch()
    markers.write_text(json.dumps([MARKER]))
    data = traced_sample("s", {100: 9_000}).trace
    monkeypatch.setattr("fla_pipeline.pipeline.load_fsa", lambda path: data)
    run_cli(monkeypatch, fsa, "--markers", markers, "--output", output)
    assert json.loads(output.read_text())["marker_results"]["A"]["alleles"] == [100] * 2


def test_command_line_warns_about_files_without_sizes(
    monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    fsa, markers = tmp_path / "s.fsa", tmp_path / "m.json"
    fsa.touch()
    markers.write_text(json.dumps([MARKER]))
    unsized = Trace("s", np.array([]), {"VIC": np.zeros(10)})
    monkeypatch.setattr("fla_pipeline.pipeline.load_fsa", lambda path: unsized)
    run_cli(monkeypatch, fsa, "--markers", markers)
    printed = capsys.readouterr()
    assert "could not be sized" in printed.err
    assert json.loads(printed.out)["marker_results"]["A"]["alleles"] == []


@pytest.mark.parametrize(
    "content, message",
    [
        (None, "not found"),
        ("{", "not valid JSON"),
        (json.dumps([{**MARKER, "bins": [9, 1]}]), "ascending"),
    ],
)
def test_command_line_fails_clearly(
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    content: str | None,
    message: str,
) -> None:
    fsa, markers = tmp_path / "s.fsa", tmp_path / "m.json"
    fsa.touch()
    if content is not None:
        markers.write_text(content)
    with pytest.raises(SystemExit) as stopped:
        run_cli(monkeypatch, fsa, "--markers", markers)
    assert stopped.value.code == 2
    assert message in capsys.readouterr().err

"""Pin the calls made from known traces, so refactoring cannot change them."""

import json

import pytest
from helpers import make_marker, traced_sample

from fla_pipeline import pipeline
from fla_pipeline.config import GlobalConfig


@pytest.mark.parametrize(
    "peaks, alleles, confidence",
    [
        ({100: 9_000}, [100, 100], 0.95),
        ({100: 9_000, 110: 8_500}, [100, 110], 0.95),
        ({100: 9_000, 98: 3_600}, [100, 100], 0.86),
        ({100: 9_000, 98: 6_300}, [100, 100], 0.59),
        ({100: 900}, [], 0.0),
    ],
)
def test_known_traces(
    peaks: dict[int, int], alleles: list[int], confidence: float
) -> None:
    sample = traced_sample("s", peaks)
    pipeline.process_samples([sample], GlobalConfig(), [make_marker(bins=(90, 120))])
    assert sample.marker_results is not None
    result = sample.marker_results["A"]
    assert result.alleles == alleles
    assert result.confidence == pytest.approx(confidence, abs=0.01)


def test_command_line_result_is_json_ready(monkeypatch: pytest.MonkeyPatch) -> None:
    sample = traced_sample("s", {100: 9_000})
    monkeypatch.setattr(pipeline, "load_fsa", lambda path: sample.trace)
    result = pipeline.run_pipeline("s.fsa", GlobalConfig(), [make_marker()])
    saved = json.loads(json.dumps(result))
    assert saved["marker_results"]["A"]["alleles"] == [100, 100]

"""Builders and app drivers shared by the tests."""

import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import numpy as np
from streamlit.testing.v1 import AppTest

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project

APP = str(Path(__file__).resolve().parents[1] / "streamlit_app.py")


def make_marker(name: str = "A", **kwargs: Any) -> MarkerConfig:
    settings: dict[str, Any] = {
        "channel": "VIC",
        "repeat_unit": 2,
        "bins": (100, 120),
        **kwargs,
    }
    return MarkerConfig(marker=name, **settings)


def open_page(
    page: str,
    markers: list[MarkerConfig] | None = None,
    config: GlobalConfig | None = None,
    samples: dict[str, Sample] | None = None,
    project: Project | None = None,
    **remembered: Any,
) -> AppTest:
    """A page with this project, in a session that remembers these values."""
    app = AppTest.from_file(APP, default_timeout=60)
    app.session_state["project"] = project or Project(
        samples=samples or {}, markers=markers or [], config=config or GlobalConfig()
    )
    for name, value in remembered.items():
        app.session_state[name] = value
    app.run()
    app.switch_page(f"interface/pages/{page}.py").run()
    assert not app.exception
    return app


def traced_sample(name: str, peaks: Mapping[Any, int]) -> Sample:
    """A sample with Gaussian VIC peaks, given as {size: height}."""
    sizes = np.arange(80, 130, 0.1)
    trace = np.zeros_like(sizes)
    for size, height in peaks.items():
        trace += height * np.exp(-((sizes - size) ** 2) / 0.18)
    return Sample(name, f"{name}.fsa", trace=Trace(name, sizes, {"VIC": trace}))


def project_in(app: AppTest) -> Project:
    return app.session_state["project"]


def button(app: AppTest, label: str) -> Any:
    return next(b for b in app.button if b.label == label)


def results_of(sample: Sample) -> dict[str, GenotypeResult]:
    assert sample.marker_results is not None
    return sample.marker_results


def plots(app: AppTest) -> list[dict[str, Any]]:
    """What each of our own plots on the page was given to draw."""
    parts: Any = app.get("bidi_component")
    return [
        json.loads(part.proto.json)
        for part in parts
        if part.proto.component_name == "flare_plot"
    ]

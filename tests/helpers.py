"""Builders and app drivers shared by the tests."""

from pathlib import Path
from typing import Any

import numpy as np
from streamlit.testing.v1 import AppTest

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.models.sample import Sample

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
    markers: list[MarkerConfig],
    config: GlobalConfig | None = None,
    samples: dict[str, Sample] | None = None,
) -> AppTest:
    app = AppTest.from_file(APP, default_timeout=60)
    app.session_state["marker_list"] = markers
    app.session_state["config"] = config or GlobalConfig()
    app.session_state["samples"] = samples or {}
    app.run()
    app.switch_page(f"interface/pages/{page}.py").run()
    assert not app.exception
    return app


def traced_sample(name: str, peaks: dict[int, int]) -> Sample:
    """A sample with Gaussian VIC peaks, given as {size: height}."""
    sizes = np.arange(80, 130, 0.1)
    trace = np.zeros_like(sizes)
    for size, height in peaks.items():
        trace += height * np.exp(-((sizes - size) ** 2) / 0.18)
    fsa = {"name": name, "smap": sizes, "channels": {"VIC": trace}}
    return Sample(name, f"{name}.fsa", fsa_data=fsa)


def button(app: AppTest, label: str) -> Any:
    return next(b for b in app.button if b.label == label)

"""Drive the real Streamlit pages to guard against crashes and lost edits."""

from pathlib import Path
from typing import Any

import numpy as np
import pytest
from pydantic import ValidationError
from streamlit.testing.v1 import AppTest

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.utils.table_builders import build_genotype_results_df
from interface.ui_marker_config import next_marker_name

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
    app.session_state["genotype_results_df"] = build_genotype_results_df(samples or {})
    app.run()
    app.switch_page(f"interface/{page}.py").run()
    assert not app.exception
    return app


def sample_with_trace() -> dict[str, Sample]:
    sizes = np.arange(80, 130, 0.1)
    trace = 9_000 * np.exp(-((sizes - 100) ** 2) / 0.18)
    fsa = {"name": "s", "smap": sizes, "channels": {"VIC": trace}}
    return {"s": Sample("s", "s.fsa", fsa_data=fsa)}


def button(app: AppTest, label: str) -> Any:
    return next(b for b in app.button if b.label == label)


def markers_in(app: AppTest) -> list[tuple[str, tuple[int, int]]]:
    return [(m.marker, m.bins) for m in app.session_state["marker_list"]]


def test_deleting_first_marker_keeps_the_others() -> None:
    a = make_marker("A")
    b = make_marker("B", bins=(200, 220))
    c = make_marker("C", bins=(300, 320))
    app = open_page("file_processor", [a, b, c])

    app.button(key=f"edit_overrides_{a.marker_uid}").click().run()
    app.button(key=f"delete_marker_{a.marker_uid}").click().run()
    app.run()

    assert not app.exception
    assert markers_in(app) == [("B", (200, 220)), ("C", (300, 320))]


def test_replacing_markers_does_not_reuse_old_widget_values() -> None:
    app = open_page("file_processor", [make_marker("Old")])
    app.session_state["marker_list"] = [make_marker("New", bins=(200, 220))]
    app.run()
    assert markers_in(app) == [("New", (200, 220))]


def test_marker_edits_survive_reruns() -> None:
    marker = make_marker()
    app = open_page("file_processor", [marker])
    app.text_input(key=f"marker_{marker.marker_uid}").set_value("Renamed").run()
    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(140).run()
    app.run()
    assert markers_in(app) == [("Renamed", (100, 140))]


def test_min_above_max_is_recoverable() -> None:
    marker = make_marker()
    app = open_page("file_processor", [marker], samples=sample_with_trace())
    assert not button(app, "Run Genotype Calling").disabled

    app.number_input(key=f"bmin_{marker.marker_uid}").set_value(200).run()
    app.run()
    assert not app.exception
    assert "above Max" in app.error[0].value
    assert button(app, "Run Genotype Calling").disabled
    assert markers_in(app) == [("A", (100, 120))]

    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(220).run()
    assert not app.error
    assert not button(app, "Run Genotype Calling").disabled
    assert markers_in(app) == [("A", (200, 220))]


@pytest.mark.parametrize(
    "settings",
    [{"bins": (400, 600)}, {"bins": (10, 25)}, {"repeat_unit": 12}],
)
def test_wide_marker_values_are_kept(settings: dict[str, Any]) -> None:
    marker = make_marker(**settings)
    app = open_page("file_processor", [marker])
    app.run()
    assert not app.exception
    assert app.session_state["marker_list"][0].model_dump() == marker.model_dump()


def test_unknown_dye_can_be_corrected() -> None:
    marker = make_marker(channel="FAM")
    app = open_page("file_processor", [marker])
    assert any("unknown dye 'FAM'" in w.value for w in app.warning)

    app.selectbox(key=f"channel_{marker.marker_uid}").set_value("6-FAM").run()
    app.run()
    assert not app.exception
    assert not app.warning
    assert app.session_state["marker_list"][0].channel == "6-FAM"


def test_polyploid_session_requires_a_supported_choice() -> None:
    app = open_page(
        "file_processor",
        [make_marker()],
        config=GlobalConfig(ploidy=4),
        samples=sample_with_trace(),
    )
    assert any("polyploid" in w.value for w in app.warning)
    assert app.radio[0].options == ["Haploid (n)", "Diploid (2n)"]
    assert app.session_state["config"].ploidy == 4
    assert button(app, "Run Genotype Calling").disabled

    app.radio[0].set_value("Diploid (2n)").run()
    assert app.session_state["config"].ploidy == 2
    assert not app.warning
    button(app, "Run Genotype Calling").click().run()
    assert not app.exception
    results = app.session_state["samples"]["s"].marker_results
    assert results["A"].alleles == [100, 100]


@pytest.mark.parametrize("count, plots", [(1, 0), (2, 1)])
def test_analysis_page_handles_few_samples(count: int, plots: int) -> None:
    samples = {
        f"s{i}": Sample(
            f"s{i}",
            "s.fsa",
            marker_results={"A": GenotypeResult("A", [100, 100 + 2 * i])},
        )
        for i in range(count)
    }
    app = open_page("population_analysis", [make_marker()], samples=samples)
    button(app, "Recalculate Distance Matrix").click().run()
    assert not app.exception
    assert len(app.get("plotly_chart")) == plots
    assert any("at least two samples" in i.value for i in app.info) == (count < 2)


def test_default_marker_name_is_unique_after_deletion() -> None:
    markers = [make_marker("Marker2"), make_marker("Marker3")]
    assert next_marker_name(markers) == "Marker4"


def test_marker_uid_is_not_exported_and_negative_bins_are_rejected() -> None:
    assert "marker_uid" not in make_marker().model_dump()
    with pytest.raises(ValidationError, match="negative"):
        make_marker(bins=(-5, 20))

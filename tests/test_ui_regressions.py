"""Drive the real Streamlit pages to guard against crashes and lost edits."""

from typing import Any

import pytest
from helpers import button, make_marker, open_page, traced_sample
from pydantic import ValidationError
from streamlit.testing.v1 import AppTest

from fla_pipeline.config import GlobalConfig
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from interface.components.markers import next_marker_name


def markers_in(app: AppTest) -> list[tuple[str, tuple[int, int]]]:
    return [(m.marker, m.bins) for m in app.session_state["marker_list"]]


def test_deleting_first_marker_keeps_the_others() -> None:
    a = make_marker("A")
    b = make_marker("B", bins=(200, 220))
    c = make_marker("C", bins=(300, 320))
    app = open_page("setup", [a, b, c])

    app.button(key=f"delete_marker_{a.marker_uid}").click().run()
    app.button(key=f"confirm_delete_{a.marker_uid}").click().run()
    app.run()

    assert not app.exception
    assert markers_in(app) == [("B", (200, 220)), ("C", (300, 320))]


def test_replacing_markers_does_not_reuse_old_widget_values() -> None:
    app = open_page("setup", [make_marker("Old")])
    app.session_state["marker_list"] = [make_marker("New", bins=(200, 220))]
    app.run()
    assert markers_in(app) == [("New", (200, 220))]


def test_marker_edits_survive_reruns() -> None:
    marker = make_marker()
    app = open_page("setup", [marker])
    app.text_input(key=f"marker_{marker.marker_uid}").set_value("Renamed").run()
    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(140).run()
    app.run()
    assert markers_in(app) == [("Renamed", (100, 140))]


def test_min_above_max_is_recoverable() -> None:
    marker = make_marker()
    app = open_page("setup", [marker], samples={"s": traced_sample("s", {100: 9_000})})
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
    app = open_page("setup", [marker])
    app.run()
    assert not app.exception
    assert app.session_state["marker_list"][0].model_dump() == marker.model_dump()


def test_unknown_dye_can_be_corrected() -> None:
    marker = make_marker(channel="FAM")
    app = open_page("setup", [marker])
    assert any("unknown dye 'FAM'" in w.value for w in app.warning)

    app.selectbox(key=f"channel_{marker.marker_uid}").set_value("6-FAM").run()
    app.run()
    assert not app.exception
    assert not app.warning
    assert app.session_state["marker_list"][0].channel == "6-FAM"


def test_polyploid_session_requires_a_supported_choice() -> None:
    app = open_page(
        "setup",
        [make_marker()],
        config=GlobalConfig(ploidy=4),
        samples={"s": traced_sample("s", {100: 9_000})},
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
    app = open_page("analysis", [make_marker()], samples=samples)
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


def test_sample_renamed_in_metadata_keeps_its_name_on_the_setup_page() -> None:
    sample = traced_sample("s", {100: 9_000})
    app = open_page("metadata", [make_marker()], samples={"s": sample})
    app.session_state["samples"]["s"].metadata["Sample Name"] = "Renamed"
    app.switch_page("interface/pages/setup.py").run()
    assert not app.exception
    assert app.session_state["samples"]["s"].name == "Renamed"

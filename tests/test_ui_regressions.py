"""Drive the real Streamlit pages to guard against crashes and lost edits."""

import json
import runpy
from pathlib import Path
from typing import Any
from unittest.mock import patch

import numpy as np
import pandas as pd
import pytest
from helpers import (
    APP,
    button,
    make_marker,
    open_page,
    plots,
    project_in,
    results_of,
    traced_sample,
)
from pydantic import ValidationError
from streamlit.testing.v1 import AppTest

from fla_pipeline import review
from fla_pipeline.config import GlobalConfig
from fla_pipeline.export.tables import peak_table
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project
from interface import session


def shown(elements: Any) -> str:
    return " ".join(e.value for e in elements)


def markers_in(app: AppTest) -> list[tuple[str, tuple[int, int]]]:
    return [(m.marker, m.bins) for m in project_in(app).markers]


def test_deleting_first_marker_keeps_the_others() -> None:
    a = make_marker("A")
    b = make_marker("B", bins=(200, 220))
    c = make_marker("C", bins=(300, 320))
    app = open_page("markers", [a, b, c])

    app.button(key="delete_marker").click().run()
    app.button(key=f"confirm_delete_{a.marker_uid}").click().run()
    app.run()

    assert not app.exception
    assert markers_in(app) == [("B", (200, 220)), ("C", (300, 320))]


def test_replacing_markers_does_not_reuse_old_widget_values() -> None:
    app = open_page("markers", [make_marker("Old")])
    project_in(app).markers = [make_marker("New", bins=(200, 220))]
    app.run()
    assert markers_in(app) == [("New", (200, 220))]


def test_marker_edits_survive_reruns() -> None:
    marker = make_marker()
    app = open_page("markers", [marker])
    app.text_input(key=f"marker_{marker.marker_uid}").set_value("Renamed").run()
    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(140).run()
    app.run()
    assert markers_in(app) == [("Renamed", (100, 140))]


def test_min_above_max_is_recoverable() -> None:
    marker = make_marker()
    app = open_page(
        "markers", [marker], samples={"s": traced_sample("s", {100: 9_000})}
    )
    app.number_input(key=f"bmin_{marker.marker_uid}").set_value(200).run()
    app.run()
    assert not app.exception
    assert "above To" in shown(app.error)
    assert markers_in(app) == [("A", (100, 120))]

    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(220).run()
    assert not app.error
    assert markers_in(app) == [("A", (200, 220))]


def test_changing_a_marker_calls_again_and_keeps_reviews() -> None:
    project = Project({"s": traced_sample("s", {100: 9_000, 110: 8_500})})
    marker = project.add_marker(make_marker(bins=(90, 104)))
    project.call_all()
    review.record_review(results_of(project.samples["s"])["A"], [])
    app = open_page("markers", project=project)
    app.number_input(key=f"bmax_{marker.marker_uid}").set_value(120).run()
    result = results_of(project_in(app).samples["s"])["A"]
    assert review.automatic_alleles(result) == [100, 110]
    assert result.alleles == [] and result.review
    assert app.session_state["changed_calls"]
    assert not project_in(app).calls_are_outdated


def test_marker_names_stay_unique() -> None:
    markers = [make_marker("A"), make_marker("B")]
    app = open_page("markers", markers)
    app.text_input(key=f"marker_{markers[0].marker_uid}").set_value("B").run()
    assert "its own name" in shown(app.error)
    assert [m.marker for m in project_in(app).markers] == ["A", "B"]


@pytest.mark.parametrize(
    "settings",
    [{"bins": (400, 600)}, {"bins": (10, 25)}, {"repeat_unit": 12}],
)
def test_wide_marker_values_are_kept(settings: dict[str, Any]) -> None:
    marker = make_marker(**settings)
    app = open_page("markers", [marker])
    app.run()
    assert not app.exception
    assert project_in(app).markers[0].model_dump() == marker.model_dump()


def test_unknown_dye_can_be_corrected() -> None:
    marker = make_marker(channel="FAM")
    app = open_page("markers", [marker])
    assert "Unknown dye 'FAM'" in shown(app.warning)

    app.selectbox(key=f"channel_{marker.marker_uid}").set_value("6-FAM").run()
    app.run()
    assert not app.exception
    assert not app.warning
    assert project_in(app).markers[0].channel == "6-FAM"


def test_polyploid_session_requires_a_supported_choice() -> None:
    app = open_page(
        "samples",
        [make_marker()],
        config=GlobalConfig(ploidy=4),
        samples={"s": traced_sample("s", {100: 9_000})},
    )
    assert "polyploid" in shown(app.warning)
    assert not project_in(app).called_samples
    button(app, "Diploid").click().run()
    assert not app.exception and not app.warning
    assert project_in(app).config.ploidy == 2
    assert results_of(project_in(app).samples["s"])["A"].alleles == [100, 100]


@pytest.mark.parametrize("count, maps", [(1, 0), (2, 1)])
def test_analysis_page_handles_few_samples(count: int, maps: int) -> None:
    samples = {
        f"s{i}": Sample(
            f"s{i}",
            "s.fsa",
            marker_results={"A": GenotypeResult("A", [100, 100 + 2 * i])},
        )
        for i in range(count)
    }
    app = open_page("results", [make_marker()], samples=samples)
    assert not app.exception
    assert [plot["kind"] for plot in plots(app)] == ["map"] * maps
    assert any("at least two samples" in i.value for i in app.info) == (count < 2)


def test_default_marker_name_is_unique_after_deletion() -> None:
    project = Project(markers=[make_marker("Marker2"), make_marker("Marker3")])
    assert project.add_marker().marker == "Marker4"


def test_marker_uid_is_not_exported_and_negative_bins_are_rejected() -> None:
    assert "marker_uid" not in make_marker().model_dump()
    with pytest.raises(ValidationError, match="negative"):
        make_marker(bins=(-5, 20))


def test_every_page_opens_with_and_without_markers() -> None:
    for markers in ([], [make_marker()]):
        project = Project({"s": traced_sample("s", {100: 9_000})}, markers)
        project.call_all()
        for page in ("traces", "samples", "markers", "results"):
            open_page(page, project=project)


def test_editing_samples_keeps_names_and_removes_marked_ones() -> None:
    project = Project(
        {n: traced_sample(n, {100: 9_000}) for n in "ab"}, [make_marker()]
    )
    project.call_all()
    edited = pd.DataFrame(
        {
            "Sample Name": ["Leaf", "b"],
            "Population": ["North", None],
            "Pool": ["", None],
            "Kind": ["Sample", "Sample"],
            "Repeat of": [None, None],
            "Remove": [False, True],
        },
        index=["a", "b"],
    )
    state: dict[str, Any] = {"project": project}
    with patch.object(session.st, "session_state", state):
        session.show_in_viewer("b", "A")
        app = open_page("samples", project=project)  # imports the page's code
        page = runpy.run_path("interface/pages/samples.py")
        page["save_samples"](edited)
        assert session.viewed() == ("a", "A")
    assert not app.exception
    (sample,) = project.samples.values()
    assert (sample.name, sample.population) == ("Leaf", "North")


def upload(app: AppTest, name: str, data: bytes) -> AppTest:
    app.file_uploader[0].upload(name, data, "application/octet-stream")
    return app.run()


def test_upload_reads_files_and_reports_missing_sizes(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    unsized = Trace("x", np.array([]), {"VIC": np.zeros(50)})
    monkeypatch.setattr("interface.components.files.load_fsa", lambda file: unsized)
    app = upload(open_page("traces"), "Leaf7_run1.fsa", b"x")
    assert not app.exception
    assert project_in(app).samples["Leaf7_run1"].name == "Leaf7"
    assert "no size standard" in shown(app.warning)


def test_a_saved_project_or_a_marker_list_can_be_dropped() -> None:
    saved = Project({"s": traced_sample("s", {100: 9_000})}, [make_marker()])
    app = upload(open_page("traces"), "mine.json", saved.to_json().encode())
    # It was saved before it was called, so it is called now.
    assert results_of(project_in(app).samples["s"])["A"].alleles == [100, 100]

    markers = json.dumps([make_marker("New").model_dump()]).encode()
    app = upload(open_page("traces"), "markers.json", markers)
    assert markers_in(app) == [("New", (100, 120))]

    app = upload(open_page("traces"), "broken.json", b"{")
    assert not app.exception
    assert "could not be opened" in shown(app.warning)


def test_bins_are_shown_and_can_be_set_by_hand() -> None:
    samples = {
        name: traced_sample(name, {size: 9_000, size + 6: 8_000})
        for name, size in {"a": 100, "b": 102}.items()
    }
    project = Project(samples, [make_marker(bins=(90, 120))])
    project.call_all()
    app = open_page("markers", project=project)
    (plot,) = plots(app)
    assert plot["kind"] == "bins" and len(plot["samples"]) == 2
    next(s for s in app.selectbox if s.label == "Bins").set_value("Set by hand").run()
    next(n for n in app.number_input if n.label == "Allele name").set_value(200)
    button(app, "Use these bins").click().run()
    assert not app.exception and not app.warning
    ladder = project_in(app).markers[0].ladder
    assert ladder is not None and ladder.fixed
    assert min(project_in(app).calls()[0].alleles) >= 190


def test_exports_of_peaks_need_no_markers() -> None:
    table = peak_table([traced_sample("s", {})], [])
    assert table.empty and "Size (bp)" in table
    project = Project({"s": traced_sample("s", {100: 9_000})}, [])
    project.call_all()
    (row,) = peak_table(list(project.samples.values()), []).to_dict("records")
    assert (row["Dye"], row["Marker"]) == ("VIC", "")


def test_clearing_the_session_returns_to_the_start_page() -> None:
    project = Project({"s": traced_sample("s", {100: 9_000})}, [make_marker()])
    app = open_page("markers", project=project)
    app.button(key="rail_clear").click().run()
    app.button(key="confirm_clear").click().run()
    app.run()
    assert not app.exception
    assert not project_in(app).samples
    assert app.title[0].value == "FLAre"


def test_an_old_streamlit_is_explained(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr("streamlit.__version__", "1.55.0")
    app = AppTest.from_file(APP).run()

    assert not app.exception
    assert "needs Streamlit 1.68 or newer, and this is 1.55.0" in shown(app.error)
    assert '"streamlit>=1.68"' in (
        Path(APP).with_name("pyproject.toml").read_text(encoding="utf-8")
    )

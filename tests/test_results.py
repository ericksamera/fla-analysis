"""The Results page."""

import json
from typing import Any

import pytest
from helpers import button, make_marker, open_page, project_in
from reference import MARKERS, reference_calls
from streamlit.testing.v1 import AppTest

from fla_pipeline.config import MarkerConfig
from fla_pipeline.models.genotype import PEAK_LIST, GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.project import Project


def reference_project(populations: bool = True) -> Project:
    project = Project(markers=[make_marker(name, bins=(90, 220)) for name in MARKERS])
    for call in reference_calls():
        sample = project.samples.setdefault(
            call.sample_id,
            Sample(
                call.sample_id,
                "",
                metadata={"Population": call.population} if populations else {},
                marker_results={},
            ),
        )
        assert sample.marker_results is not None
        sample.marker_results[call.marker] = call.result
    return project


def pick(app: AppTest, label: str, option: str) -> None:
    control: Any = next(b for b in app.segmented_control if b.label == label)
    control.set_value(option).run()
    assert not app.exception


def texts(app: AppTest) -> str:
    return " ".join(e.value for e in [*app.caption, *app.info, *app.markdown])


def distance_options(app: AppTest) -> Any:
    return next(s for s in app.selectbox if s.label == "Distance")


def test_map_and_tree_of_samples_and_populations() -> None:
    app = open_page("results", project=reference_project())
    assert "FST over all markers: 0.222" in texts(app)

    for between, options in (
        ("Populations", ["Nei (1983)", "Nei (1972)", "FST"]),
        ("Samples", ["Bruvo", "Shared alleles"]),
    ):
        pick(app, "Between", between)
        assert distance_options(app).options == options
        for view in ("Tree", "Map"):
            pick(app, "Show", view)
            for metric in options:
                distance_options(app).select(metric).run()
                assert not app.exception
    assert project_in(app).distance_config.metric == "shared_alleles"
    assert project_in(app).distance_config.population_metric == "fst"


def test_settings_can_be_changed_again_and_again() -> None:
    app = open_page("results", project=reference_project())
    for limit in (0.5, 0.6, 0.7):
        app.slider[0].set_value(limit).run()
        assert project_in(app).distance_config.min_confidence == limit


def test_tree_with_few_markers_says_why_it_has_no_support_numbers() -> None:
    app = open_page("results", project=reference_project())
    pick(app, "Show", "Tree")

    assert "needs at least 5 markers and this tree uses 3" in texts(app)


def test_one_population_is_explained() -> None:
    app = open_page("results", project=reference_project(populations=False))
    assert "FST over all markers" not in texts(app)
    pick(app, "Between", "Populations")

    assert "All samples are in one population." in texts(app)


def test_two_samples_are_too_few_for_a_tree() -> None:
    project = reference_project()
    project.samples = {name: project.samples[name] for name in ("n1", "r1")}
    app = open_page("results", project=project)
    pick(app, "Show", "Tree")

    assert "at least three samples" in texts(app)


def test_calls_that_are_all_doubtful_leave_nothing_to_show() -> None:
    project = reference_project()
    for sample in project.samples.values():
        for result in (sample.marker_results or {}).values():
            result.confidence = 0.1
    app = open_page("results", project=project)

    assert "No call can be used yet" in texts(app)


@pytest.mark.parametrize("view", ["Map", "Tree"])
def test_peak_lists_alone(view: str) -> None:
    marker = MarkerConfig(
        marker="L", channel="VIC", repeat_unit=7, bins=(90, 220), read_as="peaks"
    )
    project = Project(markers=[marker])
    for name, peaks in {"a": [100, 107], "b": [100, 114], "c": [107, 114, 121]}.items():
        result = GenotypeResult("L", peaks, strategy=PEAK_LIST)
        project.samples[name] = Sample(name, "", marker_results={"L": result})
    app = open_page("results", project=project)
    pick(app, "Show", view)

    assert "Samples by shared peaks" in texts(app)


def test_export_dialog_offers_every_format() -> None:
    app = open_page("results", project=reference_project())
    button(app, "Export").click().run()

    assert not app.exception
    buttons: Any = app.get("download_button")
    labels = {b.label for b in buttons}
    assert {"GenAlEx", "STRUCTURE", "Genepop"} <= labels


def test_project_with_an_old_distance_measure_opens() -> None:
    data = json.loads(reference_project().to_json())
    data["distance_config"] = {"metric": "nei", "debug_mode": True}

    app = open_page("results", project=Project.from_dict(data))
    assert distance_options(app).value == "shared_alleles"

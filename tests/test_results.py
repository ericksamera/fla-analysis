"""The Results page."""

import json
from typing import Any

import numpy as np
import pandas as pd
import pytest
from helpers import button, make_marker, open_page, project_in
from reference import MARKERS, reference_calls
from streamlit.testing.v1 import AppTest

from fla_pipeline.analysis.allele_counts import count_alleles
from fla_pipeline.analysis.hwe_analysis import HweTest
from fla_pipeline.config import MarkerConfig
from fla_pipeline.export import EXPORTERS
from fla_pipeline.models.genotype import PEAK_LIST, GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.project import Project
from interface.components.marker_results import (
    CHOSEN,
    HWE,
    ORANGE,
    marker_table,
    row_style,
)
from interface.components.population_results import (
    closest_and_furthest,
    distance_table,
)
from interface.plotting.population_plots import (
    SYMBOL_TEXT,
    described,
    map_payload,
    marker_styles,
    with_symbol,
)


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
    (overall,) = app.metric
    assert (overall.label, overall.value) == ("FST over all markers", "0.222")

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
    assert not app.metric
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
    shown = texts(app)
    for name, exporter in EXPORTERS.items():
        assert f"**{name}**" in shown and exporter.purpose in shown
    buttons: Any = app.get("download_button")
    assert sum(b.label == "Download" for b in buttons) == len(EXPORTERS) + 2


def test_populations_have_the_symbol_they_have_on_the_map() -> None:
    populations = ["A", "B", "C"]
    styles = marker_styles(populations)
    for name in populations:
        heading = with_symbol(name, populations)
        assert heading == f"{SYMBOL_TEXT[styles[name]['symbol']]} {name}"
    assert with_symbol("A", ["A"]) == "A"


def test_project_with_an_old_distance_measure_opens() -> None:
    data = json.loads(reference_project().to_json())
    data["distance_config"] = {"metric": "nei", "debug_mode": True}

    app = open_page("results", project=Project.from_dict(data))
    assert distance_options(app).value == "shared_alleles"


def test_map_shows_variation_and_samples_in_one_place() -> None:
    project = reference_project()
    for name in ("n2", "n3"):
        project.samples[name].marker_results = project.samples["n1"].marker_results
    app = open_page("results", project=project)
    assert "19 samples are in 17 places." in texts(app)

    labels = {name: name for name in "abc"}
    coords = pd.DataFrame([[0, 0], [0, 0], [1, 0]], index=list("abc"))
    about = described(list("abc"), labels, dict.fromkeys("abc", "North"))
    plot = map_payload(coords, [0.4213, 0.1], about)
    assert plot["axes"] == [
        "Axis 1 (42.1% of the variation)",
        "Axis 2 (10.0% of the variation)",
    ]
    assert [place["samples"] for place in plot["places"]] == [[0, 1], [2]]


def test_a_distance_offered_twice_is_one_setting() -> None:
    app = open_page("results", project=reference_project())
    pick(app, "Between", "Populations")
    for i, chosen in ((0, "fst"), (1, "nei_1972"), (0, "nei_1983")):
        [s for s in app.selectbox if s.label == "Distance"][i].select(chosen).run()
        assert not app.exception
        both = [s.value for s in app.selectbox if s.label == "Distance"]
        assert both == [chosen, chosen]
        assert project_in(app).distance_config.population_metric == chosen


def test_the_open_tab_and_marker_are_remembered() -> None:
    app = open_page("results", project=reference_project())
    names = [tab.label for tab in app.tabs]
    assert names == ["Map and tree", "Populations", "Markers"]
    assert app.session_state["results_tabs"] == "Map and tree"

    app = open_page(
        "results",
        project=reference_project(),
        results_open="Markers",
        results_marker=MARKERS[1],
    )
    assert app.session_state["results_tabs"] == "Markers"
    assert f"**{MARKERS[1]}: allele frequencies**" in texts(app)
    # A tab or a marker that is gone is no problem.
    app = open_page(
        "results",
        project=reference_project(),
        results_open="Shared peaks",
        results_marker="gone",
    )
    assert not app.exception
    assert app.session_state["results_tabs"] == "Map and tree"


def test_the_table_of_markers_has_the_tests_of_each_population() -> None:
    counts = count_alleles(reference_project().analysis_calls())
    names = [f"P{i}" for i in range(len(counts[0].samples))]
    tests = [HweTest(MARKERS[0], "P0", 20, 0.01, 0.0312), HweTest(MARKERS[0], "P1", 3)]
    table = marker_table(counts, names, tests)
    row = table.iloc[0]
    assert row["", "Marker"] == MARKERS[0]
    assert [row[HWE, with_symbol(name, names)] for name in names[:2]] == ["0.031", "–"]
    styles = row_style(row, MARKERS[0], {(MARKERS[0], with_symbol("P0", names))})
    assert styles.count(ORANGE) == 1 and set(styles) == {ORANGE, CHOSEN}
    assert ("", "FST") in table
    assert ("", "FST") not in marker_table(counts, ["P0"], [])


def test_distances_between_populations_in_words_and_colors() -> None:
    names = ["A", "B", "C"]
    matrix = np.array([[0, 0.2, 0.4], [0.2, 0, np.inf], [0.4, np.inf, 0]])
    assert closest_and_furthest(matrix, names).endswith(
        "A and B are the closest, A and C the furthest apart."
    )
    assert not closest_and_furthest(matrix[:2, :2], names[:2])
    table = distance_table(matrix, names)
    texts_of: Any = table
    assert texts_of.data.to_numpy().tolist() == [
        ["", "", ""],
        ["0.200", "", ""],
        ["0.400", "–", ""],
    ]
    assert "0.40)" in table.to_html() and "0.20)" in table.to_html()
    distance_table(np.zeros((2, 2)), names[:2]).to_html()  # nothing to divide by

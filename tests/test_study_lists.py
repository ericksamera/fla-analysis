"""The sample list, the table of markers, and wells."""

import json
from typing import Any

import pytest
from helpers import make_marker, open_page, traced_sample

from fla_pipeline.config import MarkerConfig
from fla_pipeline.marker_table import edited_markers, overlapping
from fla_pipeline.models.sample import BLANK, Sample
from fla_pipeline.project import Project
from fla_pipeline.repeats import likely_sources
from fla_pipeline.sample_list import match_list, read_sample_list

DYES = ["6-FAM", "VIC", "NED", "PET"]


# --- Sample list ---


@pytest.mark.parametrize(
    "text",
    [
        "Sample\tPopulation\n3\tNorth\nBBM-04\tRiver\n",
        "\ufeffPopulation,ID,Notes\nNorth,3.0,x\n\nRiver,BBM-04,\n",
        "3;North\r\nBBM-04;River\r\n;\r\n",
    ],
)
def test_lists_from_a_spreadsheet(text: str) -> None:
    assert read_sample_list(text) == {"3": "North", "BBM-04": "River"}


@pytest.mark.parametrize(
    ("text", "problem"),
    [
        ("just some text", "two columns"),
        ("Tree\tHeight\tSoil\n1\t2\t3", "Name the columns"),
        ("Sample,Population\n3,North\n3,River", "twice"),
        ("Sample,Population\n3,", "No row"),
    ],
)
def test_lists_that_cannot_be_used(text: str, problem: str) -> None:
    with pytest.raises(ValueError, match=problem):
        read_sample_list(text)


def named(*files: str) -> dict[str, Sample]:
    return {f: Sample(f, "", metadata={"Sample Name": f.split("_")[0]}) for f in files}


def test_a_row_covers_all_pools_and_repeats() -> None:
    samples = named(
        "3_POOL1-F_A1_Sample_20241011_153128",
        "3_POOL2-F_A2_Sample_20241011_165821",
        "3-rep2_POOL1_H1_Sample_20241012_101010",
        "14_POOL1-F_E1_Sample_20241011_161455",
        "NTC_POOL1_H12_Sample_20241011_161455",
    )
    match = match_list({"3": "North", "99": "River"}, samples)

    assert list(match.populations) == list(samples)[:3]
    assert match.not_listed == ["14"]  # a blank has no population
    assert match.not_loaded == ["99"]


def test_the_project_keeps_the_list_for_files_added_later() -> None:
    project = Project(named("3_POOL1_x"), sample_list={"3": "North", "4": "River"})
    project.use_sample_list()
    project = Project.from_dict(json.loads(project.to_json()))
    project.samples["3_POOL1_x"].metadata["Population"] = "Changed by hand"
    project.samples |= named("4_POOL1_x")
    project.use_sample_list(only=["4_POOL1_x"])

    found = [sample.population for sample in project.samples.values()]
    assert found == ["Changed by hand", "River"]


# --- Marker table ---


def table(
    markers: list[MarkerConfig],
    edited: dict[int, dict[str, Any]] | None = None,
    added: list[dict[str, Any]] | None = None,
    deleted: tuple[int, ...] = (),
) -> Any:
    return edited_markers(markers, edited or {}, added or [], deleted, DYES)


def called_project() -> Project:
    project = Project(
        {"s": traced_sample("s", {101: 9_000, 125: 9_000})},
        [make_marker("A", bins=(99, 110)), make_marker("B", bins=(118, 128))],
    )
    project.call_all()
    return project


def test_swapped_names_keep_their_genotypes() -> None:
    project = called_project()
    before = {c.marker: c.alleles for c in project.calls()}
    rows, problems = table(
        project.markers, {0: {"Marker": "B"}, 1: {"Marker": "A", "Pool": "Pool1"}}
    )
    project.use_marker_table(rows)

    assert not problems
    assert {c.marker: c.alleles for c in project.calls()} == {
        "A": before["B"],
        "B": before["A"],
    }
    assert [(m.marker, m.pool) for m in project.markers] == [("B", ""), ("A", "Pool1")]


def test_rows_can_be_added_and_removed() -> None:
    project = called_project()
    new = {"Marker": "C", "Pool": None, "Dye": "fam", "From": 90, "To": 120.0}
    rows, problems = table(
        project.markers, added=[new | {"Repeat": 3}, {}], deleted=(0,)
    )
    project.use_marker_table(rows)

    assert not problems
    assert [m.marker for m in project.markers] == ["B", "C"]
    added = project.markers[1]
    assert (added.channel, added.bins, added.repeat_unit) == ("6-FAM", (90, 120), 3)


@pytest.mark.parametrize(
    ("change", "problem"),
    [
        ({"Marker": ""}, "needs a name"),
        ({"Marker": "B"}, "twice"),
        ({"Dye": "TAMRA"}, "dye must be"),
        ({"From": None}, "whole numbers"),
        ({"From": 200}, "above To"),
        ({"Repeat": 0}, "Repeat below 1"),
    ],
)
def test_mistakes_in_the_table_are_explained(
    change: dict[str, Any], problem: str
) -> None:
    project = called_project()
    _, problems = table(project.markers, {0: change})

    assert len(problems) == 1 and problem in problems[0]


def test_overlap_only_matters_in_one_tube() -> None:
    def pair(first: str, second: str, dye: str = "VIC") -> list[MarkerConfig]:
        return [
            make_marker("A", bins=(100, 120), pool=first),
            make_marker("B", bins=(115, 130), pool=second, channel=dye),
        ]

    assert overlapping(pair("Pool1", "Pool1")) == [("A", "B")]
    assert overlapping(pair("", "Pool1")) == [("A", "B")]
    assert overlapping(pair("Pool1", "Pool2")) == []
    assert overlapping(pair("", "", dye="NED")) == []


# --- Wells ---


def test_a_blank_with_the_peaks_of_its_neighbor() -> None:
    places = {"blank": "B2", "beside": "A1", "far": "B4", "other": "B3"}
    samples = {}
    for name, well in places.items():
        size = 104 if name != "other" else 110
        samples[name] = traced_sample(name, {size: 9_000})
        trace = samples[name].trace
        assert trace is not None
        trace.well, trace.plate = well, "P1"
    samples["blank"].kind = BLANK
    project = Project(samples, [make_marker()])
    project.call_all()

    assert likely_sources("blank", project.samples) == ["beside"]
    app = open_page("samples", project=project)
    (row,) = [t.value for t in app.dataframe if "Kind" in t.value][0].to_dict("records")
    assert row["Difference"] == "A; same peaks as beside, in a well next to it"

    saved = Project.from_dict(json.loads(project.to_json()))
    trace = saved.samples["beside"].trace
    assert trace is not None and (trace.well, trace.plate) == ("A1", "P1")


# --- Screens ---


def test_dialogs_open() -> None:
    project = called_project()
    project.markers[0].pool = "Pool1"
    project.sample_list = {"s": "North"}
    for page, label in (("samples", "Sample list..."), ("markers", "All markers...")):
        app = open_page(page, project=project)
        next(b for b in app.button if b.label == label).click().run()
        assert not app.exception
    app = open_page("samples", project=project)
    next(b for b in app.button if b.label == "Sample list...").click().run()
    next(b for b in app.button if b.label == "Use this list").click().run()
    assert project.samples["s"].population == "North"

"""Samples run in several files, each with its own set of markers."""

import json
from typing import Any

import numpy as np
import pytest
from helpers import button, make_marker, open_page, project_in, traced_sample

from fla_pipeline.config import DistanceConfig, MarkerConfig
from fla_pipeline.export import EXPORTERS
from fla_pipeline.models.sample import Sample
from fla_pipeline.pools import name_without_pool, pool_in_name
from fla_pipeline.project import Project
from fla_pipeline.repeats import suggest_roles
from interface.viewer.payload import viewer_payload

# Both are VIC and share a range, but their alleles are never at the same sizes.
START = {"Pool1": 101.0, "Pool2": 102.4}
REPEAT = {"Pool1": 4, "Pool2": 3}


def files(pool: str, count: int = 12, population: str = "North") -> dict[str, Sample]:
    random = np.random.default_rng(len(pool) + int(pool[-1]))
    found = {}
    for number in range(count):
        sample_id = f"{number}_{pool.upper()}-F_A{number}"
        first, second = START[pool] + REPEAT[pool] * random.integers(0, 5, 2)
        sample = traced_sample(sample_id, {first: 9_000, second + 0.001: 8_000})
        sample.metadata = {"Sample Name": str(number), "Population": population}
        sample.pool = pool
        found[sample_id] = sample
    return found


def markers(*pools: str, assigned: bool = True) -> list[MarkerConfig]:
    return [
        make_marker(
            f"In{pool}",
            repeat_unit=REPEAT[pool],
            bins=(99, 120),
            pool=pool if assigned else "",
        )
        for pool in pools
    ]


def two_pools() -> Project:
    project = Project(files("Pool1") | files("Pool2"), markers("Pool1", "Pool2"))
    project.call_all()
    return project


def shown(app: Any) -> str:
    return " ".join(e.value for e in [*app.markdown, *app.caption, *app.info])


# --- Names ---


@pytest.mark.parametrize(
    ("name", "pool"),
    [
        ("4_POOL1-F_B1_Sample_20241011_153129", "Pool1"),
        ("W-03 pool 2", "Pool2"),
        ("mixA_W3", "MixA"),
        ("4_Pool_B1", ""),  # that is a well
        ("Liverpool1_x", ""),
        ("Whirlpool", ""),
    ],
)
def test_pool_in_a_file_name(name: str, pool: str) -> None:
    assert pool_in_name(name) == pool


@pytest.mark.parametrize(
    ("file", "name", "expected"),
    [
        ("4_POOL1_B1", "4", "4"),
        ("4-Pool2_B1", "4-Pool2", "4"),
        ("Pool1_7_B1", "Pool1", "7"),
    ],
)
def test_sample_name_without_its_pool(file: str, name: str, expected: str) -> None:
    sample = Sample(file, "", metadata={"Sample Name": name})
    assert name_without_pool(sample) == expected


def named_files(*names: str) -> dict[str, Sample]:
    return {n: Sample(n, "", metadata={"Sample Name": n.split("_")[0]}) for n in names}


def test_files_from_two_pools_are_not_suggested_as_repeats() -> None:
    samples = named_files("4_POOL1_A1", "4_POOL2_A1", "4_POOL2_B1", "NTC_POOL1_C1")
    found = suggest_roles(samples)

    assert [role.pool for role in found.values()] == [
        "Pool1",
        "Pool2",
        "Pool2",
        "Pool1",
    ]
    repeats = {i: role.repeat_of for i, role in found.items() if role.repeat_of}
    assert repeats == {"4_POOL2_B1": "4_POOL2_A1"}
    assert found["NTC_POOL1_C1"].kind == "Blank"


def test_one_pool_is_only_suggested_if_pools_are_in_use() -> None:
    samples = named_files("4_POOL1_A1", "5_POOL1_A1")

    assert suggest_roles(samples) == {}
    assert {r.pool for r in suggest_roles(samples, ["pool1"]).values()} == {"pool1"}


# --- Calling ---


def test_pools_together_give_the_same_genotypes_as_apart() -> None:
    together = two_pools()
    calls = {(c.sample_id, c.marker): c.result for c in together.calls()}
    assert len(calls) == 24  # nothing is looked for in the other pool's files

    for pool in ("Pool1", "Pool2"):
        apart = Project(files(pool), markers(pool, assigned=False))
        apart.call_all()
        for call in apart.calls():
            result = calls[call.sample_id, call.marker]
            assert result.alleles == call.alleles
            assert result.confidence == call.result.confidence


def test_a_file_without_a_pool_only_gets_markers_for_all_files() -> None:
    project = two_pools()
    project.markers.append(make_marker("Any", channel="NED"))
    project.samples["0_POOL1-F_A0"].pool = ""
    project.call_all()

    found = [c.marker for c in project.calls() if c.sample_id == "0_POOL1-F_A0"]
    assert found == ["Any"]


# --- Joining ---


def test_files_of_one_sample_become_one_sample() -> None:
    project = two_pools()
    calls = project.analysis_calls()

    assert len({c.sample_id for c in calls}) == 12
    assert len(calls) == 24
    table = EXPORTERS["GenAlEx"].export(calls).splitlines()
    assert table[0].startswith("2,12,1,12")
    assert all("0" not in row.split(",")[2:] for row in table[3:])


def test_a_population_in_one_file_is_enough() -> None:
    project = two_pools()
    for sample in project.samples.values():
        if sample.pool == "Pool1":
            del sample.metadata["Population"]
    assert {c.population for c in project.analysis_calls()} == {"North"}

    project.samples["3_POOL1-F_A3"].metadata["Population"] = "River"
    assert project.joined().differing == ["3"]


def test_missing_and_doubled_files_are_found() -> None:
    project = two_pools()
    del project.samples["5_POOL2-F_A5"]
    copy = traced_sample("again", {101: 9_000})
    copy.metadata = {"Sample Name": "6"}
    copy.pool = "Pool1"
    project.samples["again"] = copy
    joined = project.joined()

    assert joined.missing == {"5_POOL1-F_A5": ["Pool2"]}
    assert joined.unclear == ["6"]
    assert joined.first["6_POOL2-F_A6"] == "6_POOL2-F_A6"
    # Once it is known to be a repeat, the others can be joined.
    copy.repeat_of = "6_POOL1-F_A6"
    assert project.joined().unclear == []
    assert project.joined().first["6_POOL2-F_A6"] == "6_POOL1-F_A6"


def test_markers_find_their_pool_by_their_peaks() -> None:
    samples = files("Pool1") | files("Pool2")
    for sample in samples.values():
        assert sample.trace is not None
        if sample.pool == "Pool2":
            sample.trace.channels["NED"] = sample.trace.channels.pop("VIC")
    project = Project(samples, markers("Pool1", "Pool2", assigned=False))
    project.markers[1].channel = "NED"
    project.call_all()

    assert project.suggest_marker_pools() == {"InPool1": "Pool1", "InPool2": "Pool2"}


def test_pools_are_saved() -> None:
    project = Project.from_dict(json.loads(two_pools().to_json()))

    assert project.pools == ["Pool1", "Pool2"]
    assert {s.pool for s in project.samples.values()} == {"Pool1", "Pool2"}


# --- Screens ---


def test_viewer_only_shows_markers_of_the_pool() -> None:
    project = two_pools()
    payload = viewer_payload(project, "4_POOL2-F_A4", "InPool2", [], 0.8)

    assert [m["name"] for m in payload["markers"]] == ["InPool2"]
    assert payload["sample"]["name"] == "4 (Pool2)"
    notes = {row["name"]: row["note"] for row in payload["samples"]}
    assert notes["4 (Pool1)"] == "other pool"


def test_every_page_works_with_pools() -> None:
    project = two_pools()
    del project.samples["5_POOL2-F_A5"]
    for page in ("traces", "samples", "markers", "results"):
        app = open_page(page, project=project)
        assert not app.exception
        if page == "samples":
            assert "12 samples · 23 files" in shown(app)
            assert "No file in Pool2: 5." in shown(app)


def test_samples_with_few_markers_are_left_out_of_the_map() -> None:
    project = two_pools()
    del project.samples["5_POOL2-F_A5"]
    project.distance_config = DistanceConfig(min_marker_share=0.6)
    app = open_page("results", project=project)

    assert "less than 60% of the markers: 5." in shown(app)


def test_markers_that_overlap_are_left_to_a_person() -> None:
    project = two_pools()
    for marker in project.markers:
        marker.pool = ""
    project.call_all()

    assert project.suggest_marker_pools() == {}
    app = open_page("samples", project=project)
    assert "Looked for in every file: InPool1, InPool2." in shown(app)


def test_marker_pools_are_offered_and_used() -> None:
    project = two_pools()
    for sample in project.samples.values():
        assert sample.trace is not None
        if sample.pool == "Pool2":
            sample.trace.channels["NED"] = sample.trace.channels.pop("VIC")
    project.markers[1].channel = "NED"
    for marker in project.markers:
        marker.pool = ""
    project.call_all()
    app = open_page("samples", project=project)
    assert "InPool1 in Pool1; InPool2 in Pool2" in shown(app)

    button(app, "Use these pools").click().run()
    assert not app.exception
    assert [m.pool for m in project_in(app).markers] == ["Pool1", "Pool2"]
    assert len(project_in(app).calls()) == 24

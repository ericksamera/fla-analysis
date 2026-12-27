"""The made-up plate on the start page."""

from pathlib import Path
from typing import Any
from xml.etree import ElementTree

from helpers import APP, button, open_page, project_in, results_of
from streamlit.testing.v1 import AppTest

from fla_pipeline import example, review
from fla_pipeline.analysis.allele_counts import count_alleles
from fla_pipeline.analysis.fst_analysis import fst
from interface.components.start_picture import ROWS, start_picture

CITATION = (Path(APP).parent / "CITATION.cff").read_text(encoding="utf-8").lower()


def test_the_example_has_what_it_is_meant_to_show() -> None:
    project = example.example_project()
    assert len(project.samples) == 42 and len(project.markers) == 6
    waiting = {
        (c.sample_id, c.marker): c.result.qc_flags[0]
        for c in project.calls()
        if review.needs_review(c.result)
    }
    failed = {(example.FAILED, m.marker) for m in project.markers}
    assert set(waiting) == {
        *failed,
        (example.FAR_ALLELE, "Ex01"),
        (example.SPLIT, "Ex04"),
    }
    assert "far from the usual" in waiting[example.FAR_ALLELE, "Ex01"]
    assert "right beside it" in waiting[example.SPLIT, "Ex04"]
    assert all(m.active_stutter for m in project.markers)
    sizing = project.samples["North-01"].trace
    assert sizing and sizing.sizing and not sizing.sizing.problem
    # The populations differ, so that the results have something to show.
    difference = fst(count_alleles(project.analysis_calls()))
    assert difference is not None and difference > 0.05


def test_it_opens_from_the_start_page_and_says_that_it_is_made_up() -> None:
    app = AppTest.from_file(APP, default_timeout=60).run()
    button(app, "Try an example").click().run()
    assert not app.exception
    assert "Made-up samples" in app.caption[0].value and not app.warning
    assert len(project_in(app).samples) == 42
    assert "unsaved_changes" not in app.session_state
    for page in ("samples", "markers", "results"):
        app.switch_page(f"interface/pages/{page}.py").run()
        assert not app.exception
    results = results_of(project_in(app).samples[example.FAR_ALLELE])
    assert review.call_status(results["Ex01"]) == review.CHECK

    button(app, "Remove them").click().run()
    assert not app.exception and not project_in(app).samples


def test_roles_are_only_shown_if_a_listed_sample_has_one() -> None:
    project = example.example_project()

    def columns(shown: str) -> list[str]:
        app = open_page("samples", project=project)
        control: Any = next(c for c in app.segmented_control if c.label == "Show")
        control.set_value(shown).run()
        return list(app.dataframe[0].value.columns)

    assert "Role" in columns("All")
    assert "Role" not in columns("To check")


def test_one_odd_allele_is_named_but_common_ones_are_a_warning() -> None:
    app = open_page("markers", project=example.example_project())
    table = next(d.value for d in app.dataframe if "Allele" in d.value)
    assert dict(zip(table["Allele"], table["Note"]))[187] == "Between bins"
    assert not app.warning

    project = example.example_project()
    ladder = project.markers[0].ladder
    assert ladder
    project.markers[0].ladder = ladder.model_copy(
        update={"position": ladder.position + 0.8, "fixed": True}
    )
    project.call_all()
    app = open_page("markers", project=project)
    assert any("Between the bins" in w.value for w in app.warning)


def test_the_start_page_says_what_flare_is() -> None:
    app = AppTest.from_file(APP, default_timeout=60).run()
    assert not app.exception
    assert app.title[0].value == "FLAre"
    assert app.caption[0].value.lower() in CITATION
    assert len(app.get("file_uploader")) == 2


def test_the_picture_has_a_genotype_for_every_trace() -> None:
    picture = ElementTree.fromstring(start_picture(dark=False))
    texts = [
        "".join(text.itertext()) for text in picture.iter() if text.tag[-4:] == "text"
    ]
    for name, alleles in ROWS:
        assert any(name in text for text in texts)
        assert ("/".join(map(str, alleles)) or "no call") in texts
    # Two alleles in most samples, as in the example it is taken from.
    project = example.example_project()
    for name, alleles in ROWS:
        assert results_of(project.samples[name])["Ex01"].alleles == list(alleles)

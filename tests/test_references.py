"""What to cite, for each method that a page shows."""

import re
from pathlib import Path
from typing import get_args

from helpers import button, open_page
from test_results import pick, reference_project

from fla_pipeline.config.distance_config import (
    PopulationMetric,
    SampleMetric,
    TreeMethod,
)
from fla_pipeline.config.version import __VERSION__, RELEASED
from fla_pipeline.export import EXPORTERS
from fla_pipeline.references import (
    FLARE,
    METHODS,
    PROGRAMS,
    as_bibtex,
    reference_list,
)

EVERY = [*METHODS.values(), *PROGRAMS.values()]


def test_every_choice_and_export_has_a_reference() -> None:
    choices = {
        *get_args(SampleMetric),
        *get_args(PopulationMetric),
        *get_args(TreeMethod),
    }
    assert choices <= set(METHODS)
    assert {name.split()[0] for name in EXPORTERS} <= set(PROGRAMS)


def test_references_are_complete_and_unique() -> None:
    references = reference_list(EVERY)
    assert FLARE in references
    papers = [r for r in references if r is not FLARE]
    assert len({r.key for r in papers}) == len(papers) == 20
    for paper in papers:
        assert paper.authors and paper.source and 1900 < paper.year < 2100
        assert all(re.fullmatch(r"[^,]+, ([A-Z]\. ?)+", a) for a in paper.authors)
        assert paper.kind == "book" or (paper.volume and paper.pages)
        assert not paper.doi or re.fullmatch(r"10\.\d{4,}/\S+", paper.doi)
    assert METHODS["bruvo"].references[0].short == "Bruvo et al. 2004"
    assert METHODS["fst"].references[0].text == (
        "Weir, B. S. & Cockerham, C. C. (1984). Estimating F-statistics for the "
        "analysis of population structure. Evolution, 38, 1358\u20131370. "
        "https://doi.org/10.1111/j.1558-5646.1984.tb05657.x"
    )


def test_bibtex_has_every_entry_closed() -> None:
    text = as_bibtex(reference_list(EVERY))
    assert text.count("@") == 21 and text.count("{") == text.count("}")
    assert "pages = {1358--1370}" in text
    assert "publisher = {Columbia University Press}" in text


def test_the_current_version_is_in_the_list_of_changes() -> None:
    text = (Path(__file__).parents[1] / "CHANGELOG.md").read_text(encoding="utf-8")
    assert f"\n## {__VERSION__} ({RELEASED})\n" in text


def test_the_citation_file_has_the_current_version() -> None:
    text = (Path(__file__).parents[1] / "CITATION.cff").read_text(encoding="utf-8")
    assert f"version: {__VERSION__}\n" in text
    assert f"date-released: {RELEASED}\n" in text
    assert "family-names: Samera" in text and "given-names: Gennerick J." in text
    assert FLARE.authors == ("Samera, G. J.",)


def test_the_page_cites_only_what_it_shows() -> None:
    app = open_page("results", project=reference_project())

    def cited() -> str:
        button(app, "Cite").click().run()
        assert not app.exception
        return app.code[0].value

    text = cited()
    assert "Bruvo" in text and "Gower" in text and "Guo" in text
    assert "Saitou" not in text and "Bowcock" not in text
    assert "Pritchard" not in text  # only when all methods are asked for

    pick(app, "Between", "Populations")
    pick(app, "Show", "Tree")
    text = cited()
    assert "Tateno" in text and "Saitou" in text
    assert "Bruvo" not in text and "Gower" not in text

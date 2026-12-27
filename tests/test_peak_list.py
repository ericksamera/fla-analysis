"""Markers with more peaks than a genotype can hold."""

import json
from typing import Any
from unittest.mock import patch

import numpy as np
import pytest
from helpers import button, open_page, plots, project_in, results_of
from plates import STANDARD

from fla_pipeline import review
from fla_pipeline.analysis.shared_peaks import (
    most_alike,
    presence_table,
    shared_peaks,
)
from fla_pipeline.config import MarkerConfig
from fla_pipeline.export.genalex import GenalexExporter
from fla_pipeline.models.call import short_text
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.project import Project
from interface import session
from interface.viewer.actions import handle
from interface.viewer.payload import viewer_payload

SIZES = np.arange(20, 340, 0.1)
# Read off a real plate: a 7 bp repeat with far too many peaks for one locus.
PEAKS: dict[str, dict[float, int]] = {
    "14": {
        **{203.9: 3_100, 226.6: 3_080, 231.7: 900, 233.7: 3_900, 239.8: 2_500},
        **{240.9: 2_850, 248.3: 4_850, 255.4: 5_100, 256.4: 5_200, 262.5: 1_320},
        **{269.7: 2_130, 276.9: 2_650, 291.1: 900},
    },
    "32": {
        **{189.7: 4_000, 212.3: 1_050, 233.8: 3_800, 241.0: 4_200, 248.3: 4_200},
        **{255.5: 1_750, 262.5: 3_200, 275.8: 1_100, 276.9: 1_780, 284.1: 2_100},
        **{291.1: 3_700, 298.3: 800, 319.9: 1_320},
    },
    "77": {
        **{212.3: 400, 219.5: 870, 226.6: 1_300, 233.8: 3_500, 241.0: 1_950},
        **{242.0: 950, 248.3: 5_800, 249.3: 1_500, 255.4: 5_600, 256.4: 1_150},
        **{262.5: 3_400, 263.5: 1_850, 269.7: 600, 276.9: 1_250, 284.1: 500},
    },
}


def sample(name: str, peaks: dict[float, int]) -> Sample:
    def signal(found: dict[float, int]) -> np.ndarray:
        return sum(
            (
                height * np.exp(-((SIZES - s) ** 2) / 0.1152)
                for s, height in found.items()
            ),
            np.zeros_like(SIZES),
        )

    channels = {"VIC": signal(peaks), "LIZ": signal(dict.fromkeys(STANDARD, 1_500))}
    return Sample(name, f"{name}.fsa", trace=Trace(name, SIZES, channels))


def plate(**marker: Any) -> Project:
    settings = {"channel": "VIC", "repeat_unit": 7, "bins": (185, 325), **marker}
    project = Project(
        {name: sample(name, peaks) for name, peaks in PEAKS.items()},
        [MarkerConfig(marker="M", **settings)],
    )
    project.call_all()
    return project


def names(project: Project, name: str) -> list[int]:
    """Alleles as steps from the shared 248 bp peak, whatever that is called."""
    ladder = project.markers[0].active_ladder
    assert ladder is not None
    start = ladder.bin_of(248.3)[0]
    alleles = results_of(project.samples[name])["M"].alleles
    return [248 + allele - start for allele in alleles]


def test_too_many_strong_peaks_are_never_called() -> None:
    project = plate()
    for item in project.samples.values():
        result = results_of(item)["M"]
        assert result.alleles == []
        assert review.call_status(result) == review.TOO_MANY_PEAKS
        assert "at most 2 alleles" in result.qc_flags[0]
    assert project.should_list_peaks(project.markers[0])


def test_a_peak_list_holds_every_peak_once() -> None:
    project = plate(read_as="peaks")
    # 249, 256 and 263 belong to the peak just before them.
    assert names(project, "77") == [227, 234, 241, 248, 255, 262, 276]
    result = results_of(project.samples["77"])["M"]
    assert len(result.metadata["unsure"]) == 2  # 220 and 269, but not 283
    assert review.call_status(result) == review.GOOD
    assert short_text(result) == "7 peaks"
    assert not project.should_list_peaks(project.markers[0])


def test_most_alleles_sends_a_polyploid_with_more_to_review() -> None:
    project = plate(read_as="peaks", most_alleles=8)
    statuses = {c.sample_id: review.call_status(c.result) for c in project.calls()}
    assert statuses == {"14": review.CHECK, "32": review.CHECK, "77": review.GOOD}


def test_shared_peaks_skip_the_unsure_ones() -> None:
    project = plate(read_as="peaks")
    project.samples["failed"] = sample("failed", {})
    project.call_all()
    table = presence_table(project.calls())
    assert table.loc["failed"].isna().all()
    assert table.loc["77"].isna().sum() == 1  # no sample has the other one
    shares = shared_peaks(table)
    assert shares.at["77", "77"] == 1
    assert shares.at["14", "77"] == shares.at["77", "14"] == pytest.approx(7 / 8)
    assert shares["77"].isna()["failed"]
    assert most_alike(shares)[0][:2] == ("14", "77")
    assert len(most_alike(shares)) == 3


def test_peak_lists_stay_out_of_genotype_statistics() -> None:
    project = plate(read_as="peaks")
    assert project.analysis_calls() == []
    project.add_marker(
        MarkerConfig(marker="G", channel="VIC", repeat_unit=7, bins=(300, 325))
    )
    project.call_all()
    assert {c.marker for c in project.analysis_calls()} == {"G"}
    assert "M" not in GenalexExporter().export(project.analysis_calls()).split("\n")[2]


def test_switching_undoes_reviews_and_survives_saving() -> None:
    project = plate()
    result = results_of(project.samples["77"])["M"]
    review.record_review(result, [248, 255])
    project.read_marker_as(project.markers[0], "peaks")
    project.call_all()
    result = results_of(project.samples["77"])["M"]
    assert result.review is None and len(result.review_history) == 2

    restored = Project.from_dict(json.loads(project.to_json()))
    assert restored.markers[0].lists_peaks
    assert not restored.calls_are_outdated
    assert restored.samples["77"].marker_results == project.samples["77"].marker_results


def test_the_viewer_offers_a_list_and_takes_any_number_of_peaks() -> None:
    project = plate()
    state: dict[str, Any] = {"project": project}
    with patch.object(session.st, "session_state", state):
        session.show_in_viewer("77", "M")
        call = viewer_payload(project, "77", "M", [], 0.8)["call"]
        assert call["offer"] == {"count": 3, "of": 3}
        handle({"type": "list_peaks", "marker": "M"})
        call = viewer_payload(project, "77", "M", [], 0.8)["call"]
        assert call["isList"] and call["offer"] is None
        ignored = [c["ignored"] for c in call["candidates"] if c["ignored"]]
        assert ignored

        chosen = call["alleles"][:5]
        handle({"type": "review", "sample": "77", "marker": "M", "alleles": chosen})
        result = results_of(project.samples["77"])["M"]
        assert result.alleles == chosen
        # A review settles what was unsure.
        assert presence_table(project.calls()).loc["77"].notna().all()


def test_pages_with_only_a_peak_list() -> None:
    app = open_page("markers", project=plate())
    button(app, "Switch to a peak list").click().run()
    assert not app.exception
    assert project_in(app).markers[0].lists_peaks
    assert any("Shared peaks" in m.value for m in app.markdown)

    app = open_page("results", project=project_in(app))
    assert any("Samples by shared peaks" in m.value for m in app.markdown)
    (plot,) = plots(app)
    assert plot["kind"] == "map" and plot["ofSamples"]
    for page in ("traces", "samples"):
        open_page(page, project=project_in(app))


def test_primer_peaks_are_hidden_also_in_old_projects() -> None:
    peaks = {30.0: 20_000, 100.0: 5_000}
    project = Project({"s": sample("s", peaks)})
    project.call_all()
    found = project.samples["s"].peaks
    assert found is not None and len(found["VIC"]) == 1

    data = json.loads(project.to_json())
    data["global_config"]["min_peak_position"] = 5
    assert Project.from_dict(data).config.min_peak_position == 5  # chosen on purpose
    data["called_with"]["rules"] = 3
    assert Project.from_dict(data).config.min_peak_position == 50

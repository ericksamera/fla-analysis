import json
from typing import Any

import pytest
from helpers import button, open_page, project_in, results_of, traced_sample
from streamlit.testing.v1 import AppTest

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.export.tables import review_table
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.project import Project


def call(alleles: list[int], confidence: float = 0.5) -> GenotypeResult:
    return GenotypeResult("A", alleles, confidence=confidence)


def test_edit_keeps_automatic_call_and_history_through_json() -> None:
    result = call([98, 100])
    review.record_review(result, [100, 100], reviewer="Ana", note="stutter")
    restored = GenotypeResult.from_dict(json.loads(json.dumps(result.to_dict())))

    assert restored == result
    assert restored.alleles == [100, 100]
    assert restored.confidence == 1.0
    assert review.automatic_alleles(restored) == [98, 100]
    assert review.automatic_confidence(restored) == 0.5
    assert review.call_status(restored) == review.EDITED
    (entry,) = restored.review_history
    assert (entry["reviewer"], entry["note"]) == ("Ana", "stutter")
    assert (entry["from"], entry["to"]) == ([98, 100], [100, 100])


def test_statuses() -> None:
    assert review.call_status(call([98, 98], 0.9)) == review.GOOD
    assert review.call_status(call([98, 98], 0.7)) == review.CHECK
    assert review.call_status(call([], 0.0)) == review.FAILED
    accepted, rejected = call([98, 98]), call([98, 98])
    review.record_review(accepted, [98, 98])
    review.record_review(rejected, [])
    assert review.call_status(accepted) == review.ACCEPTED
    assert review.call_status(rejected) == review.NO_CALL
    assert rejected.confidence == 0.0


def test_undo_and_reset_restore_the_call_but_keep_the_history() -> None:
    result = call([98, 100])
    before = review.snapshot(result)
    review.record_review(result, [100, 100])
    review.undo_review(result, before)
    assert (result.alleles, result.confidence, result.review) == ([98, 100], 0.5, None)

    review.record_review(result, [])
    review.reset_review(result)
    assert (result.alleles, result.confidence, result.review) == ([98, 100], 0.5, None)
    actions = [entry["action"] for entry in result.review_history]
    assert actions == ["edited", "undone", "no call", "reset"]


def test_reviews_survive_a_new_run_and_flag_changed_calls() -> None:
    old = call([98, 100])
    review.record_review(old, [100, 100], reviewer="Ana")

    same = {"A": call([98, 100], 0.6)}
    review.carry_over_reviews({"A": old}, same)
    assert same["A"].alleles == [100, 100]
    assert review.call_status(same["A"]) == review.EDITED

    changed = {"A": call([96, 100], 0.6)}
    review.carry_over_reviews({"A": old}, changed)
    assert changed["A"].alleles == [100, 100]
    assert review.automatic_alleles(changed["A"]) == [96, 100]
    assert review.call_status(changed["A"]) == review.CHECK
    review.record_review(changed["A"], [100, 100])
    assert review.call_status(changed["A"]) == review.EDITED
    assert len(changed["A"].review_history) == 2


def test_old_sessions_with_confident_failed_calls_are_corrected() -> None:
    result = GenotypeResult.from_dict({"marker": "A", "alleles": [], "confidence": 1.0})
    assert result.confidence == 0.0
    assert not result.is_valid


# --- The page itself ---


@pytest.fixture
def app() -> AppTest:
    samples = {
        "clean": traced_sample("clean", {100: 9_000, 110: 8_500}),
        "stutter": traced_sample("stutter", {100: 9_000, 98: 6_500}),
        "empty": traced_sample("empty", {}),
    }
    marker = MarkerConfig(marker="A", channel="VIC", repeat_unit=2, bins=(90, 120))
    page = open_page("setup", [marker], samples=samples)
    button(page, "Run Genotype Calling").click().run()
    page.run()
    assert not page.exception
    assert page.title[0].value == "Results & Review"
    return page


def outcome(app: AppTest, name: str) -> GenotypeResult:
    return results_of(project_in(app).samples[name])["A"]


def metrics(app: AppTest) -> dict[str, Any]:
    return {m.label: m.value for m in app.metric}


def test_queue_holds_only_doubtful_calls_and_advances(app: AppTest) -> None:
    assert metrics(app) == {
        "Calls": "3",
        "Good": "1",
        "To review": "2",
        "Reviewed": "0",
    }
    assert app.session_state["review_item"] == ("empty", "A")

    app.text_input[0].set_value("Ana").run()
    app.button(key="review_no_call").click().run()
    assert app.session_state["review_item"] == ("stutter", "A")
    assert outcome(app, "empty").review_history[0]["reviewer"] == "Ana"

    app.button(key="review_accept").click().run()
    assert not app.exception
    assert outcome(app, "stutter").alleles == [100, 100]
    assert metrics(app)["To review"] == "0"
    assert app.success[0].value == "Nothing left to review."


def test_edit_undo_and_rerun(app: AppTest) -> None:
    app.button(key="review_next").click().run()
    assert app.session_state["review_item"] == ("stutter", "A")
    typed = next(t for t in app.text_input if t.label == "Or type sizes")
    typed.set_value("98/100").run()
    app.button(key="review_save").click().run()
    assert outcome(app, "stutter").alleles == [98, 100]

    app.button(key="review_undo_button").click().run()
    assert outcome(app, "stutter").alleles == [100, 100]
    assert app.session_state["review_item"] == ("stutter", "A")

    typed = next(t for t in app.text_input if t.label == "Or type sizes")
    typed.set_value("98/100").run()
    app.button(key="review_save").click().run()
    app.switch_page("interface/pages/setup.py").run()
    button(app, "Run Genotype Calling").click().run()
    assert not app.exception
    assert outcome(app, "stutter").alleles == [98, 100]
    assert review.automatic_alleles(outcome(app, "stutter")) == [100, 100]


def test_bad_typed_sizes_cannot_be_saved(app: AppTest) -> None:
    for text in ("98/x", "98/100/102", "0/98"):
        typed = next(t for t in app.text_input if t.label == "Or type sizes")
        typed.set_value(text).run()
        assert app.error
        assert app.button(key="review_save").disabled


def test_renaming_a_marker_keeps_its_reviews(app: AppTest) -> None:
    app.button(key="review_no_call").click().run()
    app.switch_page("interface/pages/setup.py").run()
    uid = project_in(app).markers[0].marker_uid
    app.text_input(key=f"marker_{uid}").set_value("B").run()
    results = results_of(project_in(app).samples["empty"])
    assert list(results) == ["B"]
    assert results["B"].review is not None


def test_duplicate_marker_names_block_the_run() -> None:
    markers = [
        MarkerConfig(marker=name, channel="VIC", repeat_unit=2, bins=(90, 120))
        for name in ("A", "B")
    ]
    page = open_page("setup", markers, samples={"s": traced_sample("s", {100: 9_000})})
    page.text_input(key=f"marker_{markers[1].marker_uid}").set_value("A").run()
    assert "its own name" in page.error[0].value
    assert button(page, "Run Genotype Calling").disabled
    assert [m.marker for m in project_in(page).markers] == ["A", "B"]


def test_exports_include_reviews() -> None:
    sample = Sample("s", "s.fsa", marker_results={"A": call([98, 100])})
    assert sample.marker_results is not None
    review.record_review(sample.marker_results["A"], [100, 100], "Ana", "stutter")
    marker = MarkerConfig(marker="A", channel="VIC", repeat_unit=2, bins=(90, 120))
    project = Project({"s": sample}, [marker])

    row = review_table(project.calls()).iloc[0]
    assert (row["Genotype"], row["Automatic Genotype"]) == ("100/100", "98/100")
    assert (row["Status"], row["Reviewer"]) == ("Edited", "Ana")

    restored = Project.from_dict(json.loads(project.to_json())).samples["s"]
    assert restored.marker_results == sample.marker_results

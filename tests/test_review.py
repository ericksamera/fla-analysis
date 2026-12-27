import json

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


def test_the_least_certain_calls_come_first() -> None:
    samples = {
        name: Sample(name, f"{name}.fsa", marker_results={"A": call([98], confidence)})
        for name, confidence in {"good": 0.9, "weak": 0.6, "failed": 0.1}.items()
    }
    marker = MarkerConfig(marker="A", channel="VIC", repeat_unit=2, bins=(90, 120))
    calls = Project(samples, [marker]).calls()
    assert review.review_queue(calls) == [("failed", "A"), ("weak", "A")]
    assert review.review_queue(calls, 0.5) == [("failed", "A")]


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

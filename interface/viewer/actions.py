"""What the trace viewer can ask for. Runs as a callback, before the page is drawn."""

from collections.abc import Mapping
from typing import Any

import streamlit as st

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult
from interface.session import (
    note_change,
    project,
    read_marker_as,
    recall,
    review_threshold,
    set_notices,
    show_in_viewer,
    viewed,
)

Item = tuple[str, str]  # (sample_id, marker name)


def queue() -> list[Item]:
    return review.review_queue(project().calls(), review_threshold())


def next_to_check(waiting: list[Item], current: Item | None) -> Item | None:
    """The call after this one in the queue, or the first if it is not in it."""
    if current in waiting:
        return waiting[(waiting.index(current) + 1) % len(waiting)]
    return waiting[0] if waiting else None


def handle(action: Mapping[str, Any]) -> None:
    """Do one thing the viewer asked for. Unknown or outdated requests do nothing."""
    do = _ACTIONS.get(str(action.get("type")))
    if do is None or not project().samples:
        return
    try:
        do(action)
    except (KeyError, TypeError, ValueError) as error:
        set_notices([f"That could not be done: {error}"])


def _result(item: Item) -> GenotypeResult | None:
    sample = project().samples.get(item[0])
    return (sample.marker_results or {}).get(item[1]) if sample else None


# --- Moving around ---


def _go(action: Mapping[str, Any]) -> None:
    if action["sample"] in project().samples:
        show_in_viewer(action["sample"], action.get("marker"))


def _step(action: Mapping[str, Any]) -> None:
    """Another sample, keeping the marker so that samples can be compared."""
    ids = list(project().samples)
    sample_id, marker = viewed()
    show_in_viewer(ids[(ids.index(sample_id) + int(action["by"])) % len(ids)], marker)


def _next(action: Mapping[str, Any]) -> None:
    sample_id, marker = viewed()
    found = next_to_check(queue(), (sample_id, marker) if marker else None)
    if found:
        show_in_viewer(*found)


# --- Reviewing ---


def _review(action: Mapping[str, Any]) -> None:
    """Save the genotype a person chose. No alleles means a deliberate no-call."""
    item = (action["sample"], action["marker"])
    result = _result(item)
    if result is None:
        return
    alleles = [int(allele) for allele in action["alleles"]]
    ploidy = project().config.ploidy
    marker = next(m for m in project().markers if m.marker == action["marker"])
    if not marker.lists_peaks and len(alleles) not in (0, ploidy):
        raise ValueError(f"choose {ploidy} allele{'s' if ploidy > 1 else ''}.")

    waiting = queue()
    previous = review.snapshot(result)
    review.record_review(
        result,
        alleles,
        reviewer=st.session_state.get("reviewer", ""),
        note=str(action.get("note") or ""),
    )
    _remember(item, previous)
    # Move on through the queue, but stay on a call that was opened from a table.
    following = next_to_check(waiting, item)
    if item in waiting and following:
        show_in_viewer(*following)


def _reset(action: Mapping[str, Any]) -> None:
    item = (action["sample"], action["marker"])
    result = _result(item)
    if result is not None:
        previous = review.snapshot(result)
        review.reset_review(result, st.session_state.get("reviewer", ""))
        _remember(item, previous)


def _remember(item: Item, previous: dict[str, Any]) -> None:
    undo = st.session_state.get("review_undo", [])
    st.session_state["review_undo"] = [*undo, (item, previous)]
    note_change()


def _undo(action: Mapping[str, Any]) -> None:
    undo = st.session_state.get("review_undo", [])
    if not undo:
        return
    item, previous = undo[-1]
    st.session_state["review_undo"] = undo[:-1]
    result = _result(item)
    if result is not None:
        review.undo_review(result, previous, st.session_state.get("reviewer", ""))
        note_change()
        show_in_viewer(*item)


# --- Changing what is called ---


def _minimum(action: Mapping[str, Any]) -> None:
    project().config.min_peak_height = max(1, int(action["value"]))
    note_change()
    recall()


def _genotype(action: Mapping[str, Any]) -> None:
    """Make a marker of the range that was selected in a trace."""
    marker = MarkerConfig(
        marker=str(action["name"]).strip(),
        channel=action["dye"],
        repeat_unit=int(action["repeat"]),
        bins=(int(action["low"]), int(action["high"])),
        read_as=action.get("readAs", "genotype"),
    )
    project().add_marker(marker)
    note_change()
    recall()
    show_in_viewer(viewed()[0], marker.marker)


def _list_peaks(action: Mapping[str, Any]) -> None:
    """Read a marker as a peak list, because one locus can't explain its peaks."""
    marker = next(m for m in project().markers if m.marker == action["marker"])
    read_marker_as(marker, "peaks")


_ACTIONS = {
    "list_peaks": _list_peaks,
    "go": _go,
    "step": _step,
    "next": _next,
    "review": _review,
    "reset": _reset,
    "undo": _undo,
    "minimum": _minimum,
    "genotype": _genotype,
}

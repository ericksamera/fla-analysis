"""What the trace viewer can ask for. Runs as a callback, before the page is drawn."""

from collections.abc import Mapping
from typing import Any

import streamlit as st

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.size_standard import (
    FEWEST_PEAKS,
    STANDARDS,
    Sizing,
    find_sizing,
    make_sizing,
)
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.trace import Trace
from interface.session import (
    note_change,
    project,
    read_marker_as,
    recall,
    review_threshold,
    set_notices,
    show_gallery,
    show_in_viewer,
    viewed,
    viewed_gallery,
    views_standard,
)
from interface.viewer.payload import peaks_of_standard, sizing_of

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
        show_in_viewer(
            action["sample"], action.get("marker"), bool(action.get("standard"))
        )


def _gallery(action: Mapping[str, Any]) -> None:
    show_gallery(action.get("marker"))


def _step(action: Mapping[str, Any]) -> None:
    """Another sample, keeping the marker so that samples can be compared."""
    sample_id, marker = viewed()
    ids = [
        i
        for i, sample in project().samples.items()
        if marker is None or marker in (sample.marker_results or {})
    ]
    following = ids[(ids.index(sample_id) + int(action["by"])) % len(ids)]
    show_in_viewer(following, marker, views_standard())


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
    alleles = _checked_alleles(action)

    waiting = queue()
    previous = review.snapshot(result)
    review.record_review(
        result,
        alleles,
        reviewer=st.session_state.get("reviewer", ""),
        note=str(action.get("note") or ""),
    )
    _remember([(item, previous)])
    # Move on through the queue, but stay on a call that was opened from a table.
    following = next_to_check(waiting, item)
    if item in waiting and following:
        show_in_viewer(*following)


def _marker(action: Mapping[str, Any]) -> MarkerConfig:
    marker = project().marker_named(action["marker"])
    if marker is None:
        raise ValueError("this marker is not there any more.")
    return marker


def _checked_alleles(action: Mapping[str, Any]) -> list[int]:
    alleles = [int(allele) for allele in action["alleles"]]
    ploidy = project().config.ploidy
    marker = _marker(action)
    if not marker.lists_peaks and len(alleles) not in (0, ploidy):
        raise ValueError(f"choose {ploidy} allele{'s' if ploidy > 1 else ''}.")
    return alleles


def _decide(action: Mapping[str, Any]) -> None:
    """Review several samples at once, as one step to undo.

    With `alleles`, all get that genotype. Without, each keeps the one it has.
    """
    alleles = _checked_alleles(action) if "alleles" in action else None
    step = []
    for sample_id in dict.fromkeys(action["samples"]):
        item = (sample_id, action["marker"])
        result = _result(item)
        if result is None:
            continue
        previous = review.snapshot(result)
        review.record_review(
            result,
            list(result.alleles) if alleles is None else alleles,
            reviewer=st.session_state.get("reviewer", ""),
        )
        step.append((item, previous))
    if step:
        _remember(step)


def _reset(action: Mapping[str, Any]) -> None:
    item = (action["sample"], action["marker"])
    result = _result(item)
    if result is not None:
        previous = review.snapshot(result)
        review.reset_review(result, st.session_state.get("reviewer", ""))
        _remember([(item, previous)])


def _remember(step: list[tuple[Item, dict[str, Any]]]) -> None:
    """Keep how the calls were before, to undo them together."""
    undo = st.session_state.get("review_undo", [])
    st.session_state["review_undo"] = [*undo, step]
    note_change()


def _undo(action: Mapping[str, Any]) -> None:
    undo = st.session_state.get("review_undo", [])
    if not undo:
        return
    step = undo[-1]
    st.session_state["review_undo"] = undo[:-1]
    for item, previous in step:
        result = _result(item)
        if result is not None:
            review.undo_review(result, previous, st.session_state.get("reviewer", ""))
    note_change()
    first, marker = step[0][0]
    if viewed_gallery():
        show_gallery(marker)
    elif first in project().samples:
        show_in_viewer(first, marker)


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
        pool=project().samples[viewed()[0]].pool,
    )
    project().add_marker(marker)
    note_change()
    recall()
    show_in_viewer(viewed()[0], marker.marker)


# --- The size standard ---
#
# Changes are tried out on a draft, because every size in the sample depends on them.


def sizing_draft(sample_id: str) -> Sizing | None:
    draft = st.session_state.get("sizing_draft")
    return draft[1] if draft and draft[0] == sample_id else None


def _trace() -> Trace:
    trace = project().samples[viewed()[0]].trace
    if trace is None:
        raise ValueError("this sample has no trace.")
    return trace


def _current_sizing() -> Sizing:
    return sizing_draft(viewed()[0]) or sizing_of(_trace(), project().config)


def _set_draft(sizing: Sizing) -> None:
    st.session_state["sizing_draft"] = (viewed()[0], sizing)


def _place_label(action: Mapping[str, Any]) -> None:
    """Move one label to another peak, or take it off."""
    sizing = _current_sizing()
    size, scan = int(action["size"]), action.get("scan")
    if size not in sizing.sizes:
        return
    scans = {s: at for s, at in sizing.scans.items() if s != size and at != scan}
    if scan is not None:
        scans[size] = int(scan)
    peaks = peaks_of_standard(_trace(), project().config)
    _set_draft(make_sizing(sizing.standard, sizing.sizes, scans, peaks, by_hand=True))


def _find_labels(action: Mapping[str, Any]) -> None:
    """Look for all peaks, or with `keep` only for those without a label."""
    sizing = _current_sizing()
    name = str(action.get("name") or sizing.standard)
    if name in STANDARDS:
        sizes: list[int] = []
    else:
        sizes = [int(s) for s in action.get("sizes") or sizing.sizes]
        if len(sizes) < FEWEST_PEAKS or min(sizes) <= 0:
            raise ValueError(
                f"type at least {FEWEST_PEAKS} sizes, such as 50, 75, 100."
            )
    placed = {}
    if action.get("keep"):
        placed = {s: at for s, at in sizing.scans.items() if s not in sizing.misplaced}
    peaks = peaks_of_standard(_trace(), project().config)
    _set_draft(find_sizing(peaks, name, sizes, placed))


def _use_sizing(action: Mapping[str, Any]) -> None:
    draft = sizing_draft(viewed()[0])
    if draft is None:
        return
    if len(draft.scans) < FEWEST_PEAKS or not len(draft.sizes_of_scans(1)):
        raise ValueError(f"at least {FEWEST_PEAKS} labels must be placed, in order.")
    _trace().resize(draft)
    if action.get("all"):
        _size_others_like(draft)
    st.session_state.pop("sizing_draft")
    note_change()
    recall()


def _size_others_like(draft: Sizing) -> None:
    """Use the same standard for every sample that is not sized with it yet."""
    done, left = 0, 0
    sizes = () if draft.standard in STANDARDS else draft.sizes
    for sample in project().samples.values():
        trace = sample.trace
        if trace is None or trace is _trace():
            continue
        now = trace.sizing
        if now and not now.problem and now.sizes == draft.sizes:
            continue
        found = find_sizing(
            peaks_of_standard(trace, project().config), draft.standard, sizes
        )
        if found.problem:
            left += 1
        else:
            trace.resize(found)
            done += 1
    if left:
        set_notices(
            [
                f"{done} other samples were sized with {draft.standard}. {left} could "
                "not be, and need their labels checked."
            ]
        )


def _drop_sizing(action: Mapping[str, Any]) -> None:
    st.session_state.pop("sizing_draft", None)


def _list_peaks(action: Mapping[str, Any]) -> None:
    """Read a marker as a peak list, because one locus can't explain its peaks."""
    marker = _marker(action)
    read_marker_as(marker, "peaks")


_ACTIONS = {
    "list_peaks": _list_peaks,
    "place_label": _place_label,
    "find_labels": _find_labels,
    "use_sizing": _use_sizing,
    "drop_sizing": _drop_sizing,
    "go": _go,
    "step": _step,
    "next": _next,
    "gallery": _gallery,
    "review": _review,
    "decide": _decide,
    "reset": _reset,
    "undo": _undo,
    "minimum": _minimum,
    "genotype": _genotype,
}

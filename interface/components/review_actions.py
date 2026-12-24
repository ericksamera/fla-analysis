"""What the buttons, shortcuts and clicks on the review page do."""

import re
from typing import Any

import streamlit as st

from fla_pipeline import review
from fla_pipeline.models.genotype import GenotypeResult

Item = tuple[str, str]  # (sample_id, marker name)


def parse_alleles(text: str, ploidy: int) -> list[int]:
    """Read sizes typed as '98/100'. One size means homozygous when diploid."""
    parts = [p for p in re.split(r"[\s/,;]+", text.strip()) if p]
    if not all(p.isdecimal() and int(p) > 0 for p in parts):
        raise ValueError("Type whole sizes such as 98/100.")
    return complete_genotype([int(p) for p in parts], ploidy)


def complete_genotype(sizes: list[int], ploidy: int) -> list[int]:
    if len(sizes) > ploidy:
        raise ValueError(f"Choose at most {ploidy} allele{'s' if ploidy > 1 else ''}.")
    if len(sizes) == 1:
        sizes = sizes * ploidy
    return sorted(sizes)


def genotype_text(alleles: list[int]) -> str:
    return "/".join(map(str, alleles)) or "no call"


def result_for(item: Item) -> GenotypeResult | None:
    sample = st.session_state.samples.get(item[0])
    return (sample.marker_results or {}).get(item[1]) if sample else None


# --- Actions (run as callbacks, before the page is redrawn) ---


def go_to(item: Item | None) -> None:
    st.session_state["review_item"] = item


def _after_change(item: Item, previous: dict[str, Any] | None) -> None:
    state = st.session_state
    if previous is not None:
        state["review_undo"] = [*state.get("review_undo", []), (item, previous)]
    state["unsaved_reviews"] = state.get("unsaved_reviews", 0) + 1
    state["review_nonce"] = state.get("review_nonce", 0) + 1  # refresh the editor


def save_call(item: Item, alleles: list[int], note_key: str, then: Item | None) -> None:
    result = result_for(item)
    if result is None:
        return
    previous = review.snapshot(result)
    review.record_review(
        result,
        alleles,
        reviewer=st.session_state.get("reviewer", ""),
        note=st.session_state.get(note_key) or "",
    )
    _after_change(item, previous)
    go_to(then)


def reset_call(item: Item) -> None:
    result = result_for(item)
    if result is not None:
        previous = review.snapshot(result)
        review.reset_review(result, st.session_state.get("reviewer", ""))
        _after_change(item, previous)


def undo_last() -> None:
    stack = st.session_state.get("review_undo", [])
    if not stack:
        return
    item, previous = stack[-1]
    st.session_state["review_undo"] = stack[:-1]
    result = result_for(item)
    if result is not None:
        review.undo_review(result, previous, st.session_state.get("reviewer", ""))
        _after_change(item, None)
        go_to(item)


def open_cell(grid_key: str, sample_ids: list[str]) -> None:
    cells = st.session_state[grid_key]["selection"]["cells"]
    if cells:
        row, column = cells[0]
        if column != "Sample":
            go_to((sample_ids[row], column))


def toggle_peak(plot_key: str, picks_key: str, ploidy: int) -> None:
    points = st.session_state[plot_key]["selection"]["points"]
    sizes = [p["customdata"] for p in points if p.get("customdata") is not None]
    if sizes:
        size = sizes[0][0] if isinstance(sizes[0], (list, tuple)) else sizes[0]
        size = int(size)
        picks = list(st.session_state.get(picks_key) or [])
        if size in picks:
            picks.remove(size)
        else:
            picks = [*picks, size][-ploidy:]
        st.session_state[picks_key] = picks
    # A fresh plot key lets the same peak be clicked again.
    st.session_state["plot_nonce"] = st.session_state.get("plot_nonce", 0) + 1

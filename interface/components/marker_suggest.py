"""A range and repeat length that fit the peaks, offered for a marker."""

import streamlit as st

from fla_pipeline.analysis.standouts import settings_problem
from fla_pipeline.analysis.suggest import (
    FEWEST_SAMPLES,
    Suggestion,
    suggest_settings,
)
from fla_pipeline.config import MarkerConfig
from interface.session import (
    project,
)


def problem_of(marker: MarkerConfig) -> str:
    calls = [c for c in project().calls_of(marker) if not c.role]
    return settings_problem(marker, (c.alleles for c in calls))


def use_suggestion(uid: str, suggestion: Suggestion) -> None:
    """Fill in the fields above, which then change the marker as if typed."""
    st.session_state[f"bmin_{uid}"] = suggestion.low
    st.session_state[f"bmax_{uid}"] = suggestion.high
    if suggestion.repeat:
        st.session_state[f"repeat_{uid}"] = suggestion.repeat


def keep_range(marker: MarkerConfig) -> None:
    """Don't suggest another range again, unless this one changes."""
    kept = st.session_state.setdefault("range_kept", {})
    kept[marker.marker_uid] = marker.bins


def suggest_button(marker: MarkerConfig) -> None:
    if project().samples and st.button(
        "Suggest from peaks",
        icon=":material/auto_fix_high:",
        help="Works out the range and repeat length from the peaks of all samples",
        width="stretch",
    ):
        st.session_state["suggest_for"] = marker.marker_uid
        st.rerun()


def suggest_section(marker: MarkerConfig) -> bool:
    """A range and repeat that fit the peaks. Shown unasked if some alleles are outside.

    Returns whether there was anything to show.
    """
    uid = marker.marker_uid
    if not project().samples:
        return False
    found = suggest_settings(project(), marker)
    asked = st.session_state.get("suggest_for") == uid
    kept = st.session_state.get("range_kept", {}).get(uid) == marker.bins
    missed = found.outside if found and not found.fits(marker) and not kept else 0
    if not (asked or missed or problem_of(marker)):
        return False
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        if found is None:
            st.markdown(
                f"**Nothing to suggest** · At least {FEWEST_SAMPLES} samples need "
                f"{marker.channel} peaks that belong to no other marker.",
                width="stretch",
            )
        elif found.fits(marker):
            st.markdown(
                f"**These settings fit the peaks** · {found.samples} of {found.of} "
                "samples have peaks here.",
                width="stretch",
            )
        else:
            repeat = f", repeat {found.repeat} bp" if found.repeat else ""
            source = (
                f"Stutter is {found.repeat} bp shorter than the alleles."
                if found.repeat
                else "The stutter is too faint to tell the repeat length."
            )
            low, high = marker.bins
            outside = (
                f"{found.outside} {'has' if found.outside == 1 else 'have'} one "
                f"outside {low}\u2013{high}. "
                if found.outside
                else ""
            )
            st.markdown(
                f"**Suggested: {found.low}–{found.high} bp{repeat}** · "
                f"{found.samples} of {found.of} samples have peaks here. {outside}"
                f"{source}",
                width="stretch",
            )
            st.button(
                "Use these",
                type="primary",
                on_click=use_suggestion,
                args=(uid, found),
            )
            if missed and not asked:
                st.button("Keep mine", on_click=keep_range, args=(marker,))
        if asked:
            st.button("Close", on_click=st.session_state.pop, args=("suggest_for",))
    return True

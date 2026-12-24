"""Run genotype calling from any page, and show what it changed."""

import pandas as pd
import streamlit as st

from fla_pipeline.models.call import genotype_text
from interface.components.settings import PLOIDY_LABELS
from interface.session import forget_review_position, project


def run_calling() -> None:
    with st.spinner("Calling all samples..."):
        changes = project().call_all()
    st.session_state["changed_calls"] = [
        {
            "Sample": change.call.sample_name,
            "Marker": change.call.marker,
            "Before": genotype_text(change.before),
            "Now": genotype_text(change.after),
        }
        for change in changes
    ]
    forget_review_position()


def outdated_notice() -> None:
    if not project().calls_are_outdated:
        return
    st.warning(
        "Markers, settings or the calling rules have changed since these calls were "
        "made. Call again to update them. Your reviews will be kept."
    )
    if st.button(
        "Call again",
        icon=":material/refresh:",
        disabled=project().config.ploidy not in PLOIDY_LABELS,
    ):
        run_calling()
        st.rerun()


def changed_calls_notice() -> None:
    changes = st.session_state.get("changed_calls")
    if changes:
        many = len(changes) > 1
        with st.expander(
            f"{len(changes)} automatic genotype{'s' if many else ''} changed in the "
            "last run",
            icon=":material/difference:",
        ):
            st.dataframe(pd.DataFrame(changes), hide_index=True)

"""What the app remembers between clicks.

The work itself is one `Project`. The other keys only describe the screen.
"""

from collections.abc import Iterable
from typing import Any

import streamlit as st

from fla_pipeline.config.checks import project_warnings
from fla_pipeline.project import Project


def initialize_session_state() -> None:
    if "project" not in st.session_state:
        st.session_state["project"] = Project()


def project() -> Project:
    return st.session_state["project"]


def forget_review_position() -> None:
    """Drop the open call and the undo steps, which refer to earlier results."""
    st.session_state.pop("review_item", None)
    st.session_state.pop("review_undo", None)


def load_project(data: dict[str, Any]) -> None:
    """Validate a saved project, then replace the current one with it."""
    st.session_state["project"] = Project.from_dict(data)
    st.session_state.pop("unsaved_reviews", None)
    st.session_state.pop("changed_calls", None)
    forget_review_position()
    set_notices(project_warnings(data))


def set_notices(notices: Iterable[str]) -> None:
    """Show messages at the top of every page until they are dismissed."""
    st.session_state["notices"] = list(notices)


def show_notices() -> None:
    notices = st.session_state.get("notices")
    if notices:
        st.warning("\n".join(f"- {notice}" for notice in notices))
        st.button("Dismiss", on_click=st.session_state.pop, args=("notices",))

"""Keep unsaved work in the browser it belongs to, and offer it again later.

Nothing is stored on the server, which can restart at any time and is shared by everyone
who uses it. The browser gets one command at a time and answers it. All of that happens
in fragments, so the page itself is not drawn again.
"""

import zlib
from collections.abc import Callable
from pathlib import Path
from typing import Any
from uuid import uuid4

import streamlit as st

from fla_pipeline.project_file import (
    Autosave,
    as_arrays,
    trace_files,
    unpack,
    with_traces,
)
from interface.session import load_project, project, set_notices

MOST_OFFERED = 3
TRACES_AT_ONCE = 40
WAITING = "autosave_waiting"  # the command the browser has not answered yet

_component = st.components.v2.component(
    "flare_autosave",
    js=Path(__file__).with_suffix(".js").read_text(encoding="utf-8"),
)
Answer = Callable[[Any], None]
# What reading incomplete or damaged data can raise.
DAMAGED = (OSError, EOFError, zlib.error, ValueError, KeyError, TypeError)


def _ask(do: str, then: Answer, **details: Any) -> None:
    command = {"id": uuid4().hex, "do": do, **details}
    st.session_state[WAITING] = (command, then)


def _on_reply() -> None:
    reply: dict[str, Any] = st.session_state["autosave"].get("reply") or {}
    waiting: tuple[dict[str, Any], Answer] | None = st.session_state.get(WAITING)
    if waiting is None or reply.get("id") != waiting[0]["id"]:
        return
    then = waiting[1]
    st.session_state.pop(WAITING)
    if reply.get("error"):
        st.session_state["autosave_error"] = str(reply["error"])
        st.session_state.pop("opening", None)
    else:
        then(reply.get("result"))


def _mount() -> None:
    command, _ = st.session_state.get(WAITING) or ({}, None)
    _component(key="autosave", data=command, on_reply_change=_on_reply, height=1)


# --- Storing ---


@st.fragment
def autosave() -> None:
    """Store what changed since the last time. Runs after every page with samples."""
    error = st.session_state.get("autosave_error")
    if error and not st.session_state.get("autosave_error_shown"):
        st.session_state["autosave_error_shown"] = True
        st.toast(f"This browser can't keep unsaved work, so save often. ({error})")
    if not error:
        _store()
    _mount()


def _store() -> None:
    changes = st.session_state.get("unsaved_changes", 0)
    if changes == st.session_state.get("autosaved_changes", 0):
        return
    if not changes:
        st.session_state["autosaved_changes"] = 0
        forget_autosave()
        return
    saver = st.session_state.setdefault("autosaver", Autosave(uuid4().hex))
    part = saver.next_part(project(), changes)

    def stored(_: Any) -> None:
        saver.confirm()
        if "state" in part:
            st.session_state["autosaved_changes"] = changes

    # This replaces a part the browser has not confirmed, which is then sent again.
    _ask("save", stored, session=saver.session, **part)


def forget_autosave() -> None:
    """After saving or clearing, there is nothing left to come back to."""
    saver = st.session_state.pop("autosaver", None)
    st.session_state.pop(WAITING, None)
    if saver:
        _ask("remove", lambda _: None, session=saver.session)


# --- Coming back ---


@st.fragment
def unsaved_work() -> None:
    """Offer what this browser kept, on the start page."""
    if st.session_state.get("autosave_error"):
        return
    if "unsaved_work" not in st.session_state and WAITING not in st.session_state:
        _ask("list", lambda found: st.session_state.update({"unsaved_work": found}))
    opening = st.session_state.get("opening")
    if opening and opening["wanted"] is not None and not opening["wanted"]:
        _open(opening)
    elif opening:
        st.info("Opening your work...", icon=":material/hourglass_top:")
    else:
        for unsaved in (st.session_state.get("unsaved_work") or [])[:MOST_OFFERED]:
            _offer(unsaved)
    _mount()


def _offer(unsaved: dict[str, Any]) -> None:
    session = str(unsaved["session"])
    files = f"{unsaved['files']} file{'' if unsaved['files'] == 1 else 's'}"
    name = unsaved["name"] or "Unnamed project"
    about = f"{name}, {files}, {unsaved['time']}"
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        with st.container(gap=None):
            st.markdown("**Continue where you left off?**")
            st.text(about)  # not as Markdown, because a name can hold anything
        st.button(
            "Continue",
            type="primary",
            key=f"continue_{session}",
            on_click=_start_opening,
            args=(session, unsaved["changes"]),
        )
        st.button(
            "Discard", key=f"discard_{session}", on_click=_discard, args=(session,)
        )


def _discard(session: str) -> None:
    st.session_state["unsaved_work"] = [
        u for u in st.session_state["unsaved_work"] if u["session"] != session
    ]
    _ask("remove", lambda _: None, session=session)


def _start_opening(session: str, changes: int) -> None:
    opening: dict[str, Any] = {
        "session": session,
        "changes": int(changes),
        "wanted": None,  # not known until the project itself is here
        "traces": {},
    }
    st.session_state["opening"] = opening

    def more() -> None:
        names = opening["wanted"][:TRACES_AT_ONCE]
        if names:
            _ask("traces", _or_give_up(got_traces), session=session, names=names)

    def got_state(text: str) -> None:
        opening["state"] = unpack(text)
        opening["wanted"] = trace_files(opening["state"])
        more()

    def got_traces(found: dict[str, str]) -> None:
        for name, text in found.items():
            opening["traces"][name] = as_arrays(unpack(text))
        opening["wanted"] = opening["wanted"][len(found) :]
        more()

    _ask("state", _or_give_up(got_state), session=session)


def _or_give_up(then: Answer) -> Answer:
    def checked(result: Any) -> None:
        try:
            then(result)
        except DAMAGED as error:
            _give_up(error)

    return checked


def _give_up(error: Exception) -> None:
    st.session_state.pop("opening", None)
    set_notices([f"Your unsaved work could not be opened: {error}"])


def _open(opening: dict[str, Any]) -> None:
    st.session_state.pop("opening")
    try:
        load_project(with_traces(opening["state"], opening["traces"]))
    except DAMAGED as error:
        _give_up(error)
    else:
        # It is still not saved, and goes on in the same place.
        saver = Autosave(opening["session"])
        saver.adopt(opening["state"], project())
        changes = max(1, opening["changes"])
        st.session_state["autosaver"] = saver
        st.session_state["unsaved_changes"] = changes
        st.session_state["autosaved_changes"] = changes
        st.session_state.pop("unsaved_work", None)
    st.rerun(scope="app")

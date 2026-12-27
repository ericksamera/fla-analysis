"""What the app remembers between clicks.

The work itself is one `Project`. The other keys only describe the screen.
"""

import time
from collections.abc import Callable, Iterable
from typing import Any, TypeVar

import streamlit as st

from fla_pipeline.config import MarkerConfig
from fla_pipeline.config.checks import project_warnings
from fla_pipeline.models import sample
from fla_pipeline.models.call import Call, genotype_text
from fla_pipeline.project import Project
from fla_pipeline.review import DEFAULT_REVIEW_THRESHOLD

SUPPORTED_PLOIDY = (1, 2)
T = TypeVar("T")


def initialize_session_state() -> None:
    if "project" not in st.session_state:
        st.session_state["project"] = Project()


def project() -> Project:
    return st.session_state["project"]


def review_threshold() -> float:
    return st.session_state.get("review_threshold", DEFAULT_REVIEW_THRESHOLD)


# --- Calling ---


def recall() -> None:
    """Find peaks and call genotypes again, after anything they depend on changed.

    This takes well under a second for a plate, so nobody has to ask for it.
    """
    if project().config.ploidy not in SUPPORTED_PLOIDY:
        return
    st.session_state["changed_calls"] = [
        {
            "Sample": change.call.sample_name,
            "Marker": change.call.marker,
            "Before": genotype_text(change.before),
            "Now": genotype_text(change.after),
        }
        for change in project().call_all()
    ]
    # Undo steps refer to the results that were just replaced.
    st.session_state.pop("review_undo", None)


def marker_changed() -> None:
    """After any change to what is called: genotypes are never out of date."""
    note_change()
    recall()


def read_marker_as(marker: MarkerConfig, read_as: str) -> None:
    project().read_marker_as(marker, read_as)
    note_change()
    recall()
    # Every call of this marker is different now, on purpose.
    st.session_state.pop("changed_calls", None)


# --- Where the trace viewer is ---


def show_in_viewer(
    sample_id: str, marker: str | None = None, standard: bool = False
) -> None:
    """Show a marker, or without one the size standard or the whole trace."""
    st.session_state.pop("view_gallery", None)
    st.session_state["view_standard"] = standard
    st.session_state["view_sample"] = sample_id
    st.session_state["view_marker"] = marker


def open_traces(
    sample_id: str, marker: str | None = None, standard: bool = False
) -> None:
    """Show a sample, and go to the Traces page when this run ends."""
    show_in_viewer(sample_id, marker, standard)
    st.session_state["open_traces"] = True


def viewed() -> tuple[str, str | None]:
    """The sample and marker on screen. The marker is None for the whole trace."""
    samples = project().samples
    sample_id = st.session_state.get("view_sample")
    if sample_id not in samples:
        sample_id = next(iter(samples))
    marker = st.session_state.get("view_marker")
    if marker not in (samples[sample_id].marker_results or {}) or marker not in {
        m.marker for m in project().markers
    }:
        marker = None
    return sample_id, marker


def show_gallery(marker: str | None = None) -> None:
    """Show one marker in every sample."""
    st.session_state["view_gallery"] = marker or ""


def compare_traces(sample_ids: Iterable[str], marker: str) -> None:
    """Go to the gallery with these samples selected, one above the other."""
    first = project().joined().first
    wanted = set(sample_ids)
    files = [
        sample_id
        for sample_id, sample in project().samples.items()
        if first[sample_id] in wanted and marker in (sample.marker_results or {})
    ]
    show_gallery(marker)
    # The gallery selects them once, and not again after every change.
    st.session_state["gallery_pick"] = {"id": str(time.time_ns()), "samples": files}
    st.session_state["open_traces"] = True


def shared_marker(sample_ids: Iterable[str], calls: Iterable[Call]) -> str:
    """The first marker that all of these samples, or else one, have an allele for."""
    wanted = {name: set[str]() for name in sample_ids}
    for call in calls:
        if call.alleles and call.sample_id in wanted:
            wanted[call.sample_id].add(call.marker)
    found = list(wanted.values())
    shared = set.intersection(*found) or set.union(*found)
    return next(m.marker for m in project().markers if m.marker in shared)


def called_markers() -> list[str]:
    called = {
        name
        for sample in project().samples.values()
        for name in sample.marker_results or {}
    }
    return [m.marker for m in project().markers if m.marker in called]


def viewed_gallery() -> str | None:
    """The marker the gallery shows, or None if one sample is shown."""
    marker = st.session_state.get("view_gallery")
    names = called_markers() if marker is not None else []
    return marker if marker in names else next(iter(names), None)


def views_standard() -> bool:
    return bool(st.session_state.get("view_standard"))


def samples_to_size() -> list[str]:
    """Samples whose sizes can't be trusted yet."""
    return [
        sample_id
        for sample_id, sample in project().samples.items()
        if sample.trace and sample.trace.sizing and sample.trace.sizing.problem
    ]


def sample_labels(sample_ids: Iterable[str]) -> dict[str, str]:
    """A different name for each of these samples."""
    samples = project().samples
    return sample.sample_labels({i: samples[i] for i in sample_ids})


# --- Opening files ---


def load_project(data: dict[str, Any]) -> None:
    """Validate a saved project, then replace the current one with it."""
    open_project(Project.from_dict(data))
    set_notices(project_warnings(data))


def open_project(new: Project) -> None:
    st.session_state["project"] = new
    for key in (
        "unsaved_changes",
        "changed_calls",
        "review_undo",
        "view_sample",
        "view_marker",
        "view_standard",
        "view_gallery",
        "gallery_pick",
        "sizing_draft",
        "roles_dismissed",
    ):
        st.session_state.pop(key, None)


def note_change() -> None:
    """Count a change that would be lost if the project is not saved."""
    st.session_state["unsaved_changes"] = st.session_state.get("unsaved_changes", 0) + 1


# --- Notices ---


def set_notices(notices: Iterable[str]) -> None:
    """Show messages at the top of every page until they are dismissed."""
    st.session_state["notices"] = list(notices)


def show_notices() -> None:
    notices = st.session_state.get("notices")
    if notices:
        one = len(notices) == 1
        with st.container(horizontal=True, vertical_alignment="center"):
            st.warning(
                notices[0] if one else "\n".join(f"- {notice}" for notice in notices)
            )
            st.button("Dismiss", on_click=st.session_state.pop, args=("notices",))
    _ploidy_notice()
    _outdated_notice()


def _ploidy_notice() -> None:
    """Older projects may be polyploid. Ask, instead of calling them as diploid."""
    ploidy = project().config.ploidy
    if ploidy in SUPPORTED_PLOIDY:
        return
    st.warning(
        f"This project uses ploidy {ploidy}, but polyploid genotype calling is not "
        "available. Choose haploid or diploid to continue."
    )
    with st.container(horizontal=True):
        st.button("Haploid", on_click=set_ploidy, args=(1,))
        st.button("Diploid", on_click=set_ploidy, args=(2,))


def set_ploidy(ploidy: int) -> None:
    project().config.ploidy = ploidy
    recall()


def _outdated_notice() -> None:
    supported = project().config.ploidy in SUPPORTED_PLOIDY
    if supported and project().calls_are_outdated:
        with st.container(horizontal=True, vertical_alignment="center"):
            st.warning(
                "These genotypes were called with other settings or an older version. "
                "Call again to update them. Your reviews will be kept."
            )
            st.button("Call again", type="primary", on_click=recall)


# --- What the app does not work out twice ---


def worked_out(name: str, depends_on: object, work: Callable[[], T]) -> T:
    """A result that is only worked out again when what it depends on has changed."""
    kept = st.session_state.setdefault("worked_out", {})
    signature = repr(depends_on)
    if name not in kept or kept[name][0] != signature:
        kept[name] = (signature, work())
    return kept[name][1]

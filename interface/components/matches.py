"""Samples with the same genotype, in a small popup on the Results page."""

import streamlit as st

from fla_pipeline.analysis.matches import Matches, find_matches
from fla_pipeline.models.call import Call, genotype_text
from interface.components.cite import shown
from interface.session import compare_traces, project, sample_labels, worked_out

MOST_ROWS = 6  # of each kind


def matches_popup(calls: list[Call]) -> None:
    """Nothing, unless samples match and chance does not explain it."""
    depends_on = [(c.sample_id, c.marker, c.alleles) for c in calls]
    found = worked_out("matches", depends_on, lambda: find_matches(calls))
    matching = {name for group in found.same for name in group}
    almost = {name for pair in found.near for name in pair.samples}
    if not matching and not almost:
        return
    shown("matches")
    count = len(matching or almost)
    label = f"{count} samples {'match' if matching else 'almost match'}"
    with st.popover(label), st.container(width=360):
        _same(found)
        _near(found)
        st.caption(chance_text(found))


def _same(found: Matches) -> None:
    if not found.same:
        return
    st.markdown("**Same genotype**")
    populations = project().joined().populations
    several = len(set(populations.values())) > 1
    for group in found.same[:MOST_ROWS]:
        where = sorted({populations[name] for name in group})
        if len(where) > 1:
            about = f":orange[{' and '.join(where)}. Swapped tube?]"
        elif several:
            about = f"All {where[0]}. Clones, or sampled twice?"
        else:
            about = "Clones, or sampled twice?"
        _row(group, _marker_of(group), about)
    _more(len(found.same))


def _near(found: Matches) -> None:
    if not found.near:
        return
    st.markdown("**One allele apart**")
    for pair in found.near[:MOST_ROWS]:
        first, second = map(genotype_text, pair.genotypes)
        _row(list(pair.samples), pair.marker, f"{pair.marker}: {first} and {second}")
    _more(len(found.near))


def _row(samples: list[str], marker: str, about: str) -> None:
    with st.container(gap=None):
        st.button(
            ", ".join(sample_labels(samples).values()),
            key=f"match_{marker}_{'_'.join(samples)}",
            type="tertiary",
            icon=":material/stacked_line_chart:",
            help="Compare their traces",
            on_click=compare_traces,
            args=(samples, marker),
        )
        st.markdown(f":small[{about}]")


def _more(count: int) -> None:
    if count > MOST_ROWS:
        st.caption(f"And {count - MOST_ROWS} more.")


def _marker_of(group: list[str]) -> str:
    """The first marker that all of them, or else one, has a genotype for."""
    calls = [c for c in project().analysis_calls() if c.alleles]
    called = [{c.marker for c in calls if c.sample_id == name} for name in group]
    shared = set.intersection(*called) or called[0]
    return next(m.marker for m in project().markers if m.marker in shared)


def chance_text(found: Matches) -> str:
    count = len(found.markers)
    text = (
        f"By chance, two unrelated samples match at all {count} markers "
        f"{one_in(found.unrelated)}."
    )
    if found.siblings:
        text += f" For brothers or sisters it is {one_in(found.siblings)}."
    return text


def one_in(chance: float) -> str:
    """Two digits are enough: "1 time in 1.4 million"."""
    times = float(f"{1 / chance:.2g}")
    for size, name in ((1e9, "billion"), (1e6, "million")):
        if times >= 1000 * 1e9:
            return "less than 1 time in a trillion"
        if times >= size:
            return f"1 time in {times / size:g} {name}"
    return f"1 time in {times:,.0f}"

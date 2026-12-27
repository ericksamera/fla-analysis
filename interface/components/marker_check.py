"""Which markers can be trusted, and the calls behind each warning."""

import pandas as pd
import streamlit as st

from fla_pipeline.analysis import marker_check as signs
from fla_pipeline.analysis.marker_check import (
    FEWEST_GENOTYPES,
    MarkerCheck,
    affects_most,
    check_markers,
)
from fla_pipeline.analysis.suspects import suspects
from fla_pipeline.config import MarkerConfig
from interface.colors import dark_mode
from interface.components.cite import shown
from interface.plotting.compare_plot import plot_compared
from interface.session import (
    note_change,
    open_traces,
    project,
    sample_labels,
    worked_out,
)

WHY = {
    signs.STUTTER: "Too few heterozygotes, mostly those one repeat apart. Probably "
    "stutter that hides an allele, or alleles taken for stutter.",
    signs.DROPOUT: "Too few heterozygotes, mostly those far apart. Probably longer "
    "alleles that are too faint to be called.",
    signs.HIDDEN: "Too few heterozygotes at all sizes. Possibly an allele that does not "
    "amplify (a null allele).",
    signs.TOO_MANY: "Too many heterozygotes. Possibly stutter called as an allele, or "
    "two loci at once.",
    signs.MISSING: "Many samples have no genotype.",
    signs.ONE_ALLELE: "Only one allele, so it can't tell samples apart.",
    signs.TOO_FEW: f"Fewer than {FEWEST_GENOTYPES} genotypes, too few to tell.",
    signs.PEAKS: "A peak list, which can't be tested as a genotype.",
}
SHORT = {
    signs.STUTTER: "Too few heterozygotes one repeat apart",
    signs.DROPOUT: "Too few heterozygotes that are far apart",
    signs.HIDDEN: "Too few heterozygotes at all sizes",
    signs.TOO_MANY: "Too many heterozygotes",
    signs.MISSING: "Many without a genotype",
    signs.ONE_ALLELE: "Only one allele",
    signs.TOO_FEW: f"Fewer than {FEWEST_GENOTYPES} genotypes",
    signs.PEAKS: "Can't be tested as a genotype",
}
WHAT_TO_LOOK_AT = {
    signs.STUTTER: "These homozygotes have a tall peak one repeat away.",
    signs.DROPOUT: "These homozygotes have a small peak at a longer size.",
    signs.HIDDEN: "These have no genotype, or are weak for having two copies of an "
    "allele.",
    signs.TOO_MANY: "The shorter allele of these could be stutter.",
    signs.MISSING: "These have no genotype.",
}
CHECK, KEEP, LEFT_OUT = "Check", "Keep", "Left out"
STYLE = {
    CHECK: "color: #d97706; font-weight: 600",
    KEEP: "color: #16a34a; font-weight: 600",
}
SHOWN = 6
NONE = "–"


def current_checks() -> list[MarkerCheck]:
    current = project()
    calls, markers = current.sample_calls(), current.markers
    config = current.distance_config
    depends_on = (
        config.min_confidence,
        [(m.marker, m.repeat_unit, m.read_as) for m in markers],
        [(c.marker, c.population, c.alleles, c.result.confidence) for c in calls],
    )
    return worked_out(
        "marker_checks", depends_on, lambda: check_markers(calls, markers, config)
    )


def verdict(check: MarkerCheck, marker: MarkerConfig) -> str:
    if not marker.in_results:
        return LEFT_OUT
    if check.is_suspect:
        return CHECK
    if signs.PEAKS in check.signs:
        return "Peak list"
    return "Too few samples" if signs.TOO_FEW in check.signs else KEEP


def why(check: MarkerCheck) -> str:
    return " ".join(WHY[sign] for sign in check.signs) or "Nothing unusual."


def percent(value: float | None) -> str:
    return NONE if value is None else f"{value:.0%}"


def check_table(checks: list[MarkerCheck], markers: list[MarkerConfig]) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "Marker": check.marker,
                "Verdict": verdict(check, marker),
                "Why": "; ".join(SHORT[s] for s in check.signs) or "Nothing unusual",
                "Genotypes": check.genotypes,
                "Heterozygotes, found / expected": (
                    NONE
                    if check.found is None or check.expected is None
                    else f"{check.found:.2f} / {check.expected:.2f}"
                ),
                "Hidden alleles, at most": percent(check.hidden),
                "Missing": percent(check.missing),
            }
            for check, marker in zip(checks, markers)
        ]
    )


def marker_check_section() -> None:
    markers = project().markers
    if project().config.ploidy != 2:
        st.info("This check compares two alleles, so it needs diploid genotypes.")
        return
    checks = current_checks()
    populations = {c.population for c in project().sample_calls() if c.alleles}
    if affects_most(checks):
        st.warning(
            "Most markers have too few heterozygotes, at all sizes. That usually comes "
            "from the samples and not from the markers: related parents, or samples "
            "from several populations that are in one here."
        )
    table = check_table(checks, markers)
    with st.container(horizontal=True, vertical_alignment="center"):
        count = sum(c.is_suspect for c in checks)
        st.markdown(
            (
                f"**{count} of {len(checks)} markers to check**"
                if count
                else "**No marker looks suspicious**"
            ),
            width="stretch",
        )
        st.download_button(
            "Export report (CSV)",
            table.to_csv(index=False),
            file_name="fla_marker_check.csv",
            mime="text/csv",
            icon=":material/download:",
        )
    event = st.dataframe(
        table.style.map(lambda v: STYLE.get(v, ""), subset=["Verdict"]),
        hide_index=True,
        key="marker_check",
        on_select="rerun",
        selection_mode="single-row",
        column_config={"Why": st.column_config.TextColumn(width="medium")},
    )
    rows = event["selection"]["rows"]
    first = next((i for i, c in enumerate(checks) if c.is_suspect), None)
    chosen = rows[0] if rows and rows[0] < len(checks) else first
    if chosen is not None:
        evidence(checks[chosen], markers[chosen])
    text = (
        "Alleles are shuffled within each population to see what chance does, and "
        "p-values are corrected for the number of markers. Doubtful calls are not "
        "used until they are reviewed. A small problem can go unnoticed, above all with "
        "few samples."
    )
    if len(populations) == 1:
        text += (
            " All samples are in one population here. If they are from several, name "
            "them in Samples, because mixing them also gives too few heterozygotes."
        )
    st.caption(text)


def evidence(check: MarkerCheck, marker: MarkerConfig) -> None:
    with st.container(horizontal=True, vertical_alignment="center"):
        st.subheader(check.marker, width="stretch")
        if marker.in_results:
            if st.button("Leave out of results", icon=":material/visibility_off:"):
                _use(marker, False)
        elif st.button("Use in results again", icon=":material/visibility:"):
            _use(marker, True)
    st.markdown(why(check))
    sign = next((s for s in check.signs if s in WHAT_TO_LOOK_AT), None)
    if sign is None:
        return
    found = suspects(project(), marker, sign)
    if not found:
        st.caption("No single call stands out.")
        return
    more = f" The first {SHOWN} of {len(found)}:" if len(found) > SHOWN else ""
    st.caption(f"{WHAT_TO_LOOK_AT[sign]} Those already reviewed are not shown.{more}")
    labels = sample_labels(project().samples)
    for start in range(0, min(SHOWN, len(found)), 3):
        for column, suspect in zip(st.columns(3), found[start : start + 3]):
            with column, st.container(border=True):
                label = labels[suspect.sample_id]
                genotype = suspect.genotype or "no genotype"
                figure = plot_compared(
                    [project().samples[suspect.sample_id]],
                    [f"{label}: {genotype}"],
                    marker,
                    project().config,
                    dark_mode(),
                )
                st.plotly_chart(
                    figure,
                    config={"displayModeBar": False},
                    key=f"suspect_{suspect.sample_id}",
                )
                st.caption(suspect.why)
                if st.button(f"Open {label}", key=f"open_suspect_{suspect.sample_id}"):
                    open_traces(suspect.sample_id, check.marker)
                    st.rerun()


def _use(marker: MarkerConfig, in_results: bool) -> None:
    marker.in_results = in_results
    note_change()
    st.rerun()


def markers_note() -> None:
    """On the Results page: which markers are left out, and which look wrong."""
    left_out = [m.marker for m in project().markers if not m.in_results]
    suspect = []
    if project().config.ploidy == 2:
        checks = current_checks()
        if any(c.p_value is not None for c in checks):
            shown("marker_check")
        suspect = [
            c.marker for c in checks if c.is_suspect and c.marker not in left_out
        ]
    if not left_out and not suspect:
        return
    parts = []
    if left_out:
        parts.append(f"**Left out:** {', '.join(left_out)}.")
    if suspect:
        parts.append(f"**To check:** {', '.join(suspect)}. These can distort results.")
    with st.container(border=True, horizontal=True, vertical_alignment="center"):
        st.markdown(" ".join(parts), width="stretch")
        if st.button("Marker check"):
            st.session_state["open_marker_check"] = True
            st.switch_page("interface/pages/markers.py")

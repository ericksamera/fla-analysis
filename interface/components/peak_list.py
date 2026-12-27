"""What a marker shows that is read as a peak list."""

from typing import Any

import pandas as pd
import streamlit as st

from fla_pipeline.analysis.shared_peaks import presence_table, shared_peaks
from fla_pipeline.calling.peak_list import SMALLEST_SHARE
from fla_pipeline.config import MarkerConfig
from interface.session import (
    open_traces,
    project,
    sample_labels,
)

PRESENT, UNSURE, ABSENT = "●", "?", "–"


PRESENCE_STYLE = {
    PRESENT: "background-color: rgba(35, 128, 90, 0.2)",
    UNSURE: "background-color: rgba(245, 158, 11, 0.28)",
}


def open_row(key: str, sample_ids: list[str], marker_name: str) -> None:
    cells = st.session_state[key]["selection"]["cells"]
    if cells:
        open_traces(sample_ids[cells[0][0]], marker_name)


def peak_list_section(marker: MarkerConfig) -> None:
    calls = project().calls_of(marker)
    table = presence_table(calls)
    shares = shared_peaks(table) * 100
    if table.empty:
        st.info("No peaks in this range yet.")
        return
    names = list(sample_labels(table.index).values())
    alleles = [column[1] for column in table.columns.tolist()]
    table.columns = pd.Index(list(map(str, alleles)))
    shown = table.map(lambda v: UNSURE if pd.isna(v) else PRESENT if v else ABSENT)
    shown.insert(0, "Sample", names)
    shown["Peaks"] = [str(len(c.alleles)) for c in calls]

    with st.container(horizontal=True, vertical_alignment="center"):
        st.markdown("**Peaks in each sample**", width="stretch")
        st.download_button(
            "Export (CSV)",
            table.astype("Int64").set_axis(names).to_csv(index_label="Sample"),
            file_name=f"{marker.marker}_peaks.csv",
            mime="text/csv",
            icon=":material/download:",
        )
    key = f"peak_list_{marker.marker_uid}"
    st.dataframe(
        shown.style.map(lambda v: PRESENCE_STYLE.get(v, "")),
        key=key,
        hide_index=True,
        height="auto" if len(shown) <= 14 else 16 * 35 + 3,
        column_config={"Sample": st.column_config.TextColumn(pinned=True)},
        on_select=lambda: open_row(key, list(table.index), marker.marker),
        selection_mode="single-cell",
    )
    st.caption(
        f"{PRESENT} present: at least {project().config.min_peak_height:,} high and "
        f"{SMALLEST_SHARE:.0%} of the sample's tallest peak · {UNSURE} unsure: only one "
        f"of these, left out of comparisons · {ABSENT} absent. Select a sample to open "
        "its trace."
    )
    if len(table) > 1:
        st.markdown("**Shared peaks**")
        columns = {
            s: st.column_config.Column(name) for s, name in zip(table.index, names)
        }
        shares.insert(0, "Sample", names)
        st.dataframe(
            shares.style.format("{:.0f}%", subset=list(table.index), na_rep="–").map(
                share_color, subset=list(table.index)
            ),
            hide_index=True,
            height="auto" if len(shares) <= 14 else 16 * 35 + 3,
            column_config={
                **columns,
                "Sample": st.column_config.TextColumn(pinned=True),
            },
        )
        st.caption(
            "Peaks that two samples share, of all peaks that either one has. The "
            "number of copies is not known, so Hardy-Weinberg, FST and heterozygosity "
            "are not calculated for this marker."
        )


def share_color(percent: Any) -> str:
    if pd.isna(percent):
        return ""
    return f"background-color: rgba(35, 128, 90, {max(0.0, percent - 30) / 160:.2f})"

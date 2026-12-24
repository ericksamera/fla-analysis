from typing import Any

import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

POPULATIONS = ["#2f62d9", "#d97706", "#23805a", "#a23b9c", "#6b7280", "#c0392b"]


def plot_pcoa(
    coords: pd.DataFrame, metadata: dict[str, dict[str, Any]], color_by: str
) -> go.Figure:
    df = coords.copy()
    df["Sample"] = [metadata[sid].get("Sample Name", sid) for sid in df.index]
    df[color_by] = [str(metadata[sid].get(color_by, "Unknown")) for sid in df.index]
    fig = px.scatter(
        df,
        x="PCoA1",
        y="PCoA2",
        color=color_by,
        symbol=color_by,  # so groups never depend on color alone
        color_discrete_sequence=POPULATIONS,
        hover_name="Sample",
        labels={"PCoA1": "Axis 1", "PCoA2": "Axis 2"},
    )
    fig.update_traces(marker=dict(size=10))
    fig.update_layout(
        height=480,
        margin=dict(t=10, b=10, l=10, r=10),
        legend=dict(orientation="h", y=1.02, yanchor="bottom", title=None),
    )
    return fig

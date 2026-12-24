import pandas as pd
import plotly.graph_objects as go

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.review import CHECK, FAILED
from interface.plotting.channel_traces import add_bins

GROUPS = {
    "Called": dict(color="#2563eb", size=9, symbol="circle"),
    "Called, needs review": dict(color="#f59e0b", size=10, symbol="diamond"),
    "Not called": dict(color="rgba(128, 128, 128, 0.5)", size=6, symbol="x"),
}


def make_bin_figure(
    peaks: pd.DataFrame, marker: MarkerConfig, config: GlobalConfig
) -> go.Figure:
    """Each dot is one peak in one sample. Dots carry their sample as customdata."""
    waiting = peaks["status"].isin([CHECK, FAILED])
    members = {
        "Called": peaks["called"] & ~waiting,
        "Called, needs review": peaks["called"] & waiting,
        "Not called": ~peaks["called"],
    }
    fig = go.Figure()
    for name, style in GROUPS.items():
        group = peaks[members[name]]
        fig.add_trace(
            go.Scatter(
                x=group["size"],
                y=group["height"],
                customdata=group["sample_id"],
                mode="markers",
                name=name,
                marker=style,
                hovertext=[
                    f"{sample}<br>{size:.2f} bp, named {allele}"
                    for sample, size, allele in zip(
                        group["sample"], group["size"], group["allele"]
                    )
                ],
                hoverinfo="text",
            )
        )
    low, high = reading_range(marker, config)
    fig.update_layout(
        height=430,
        margin=dict(t=10, b=10, l=10, r=10),
        legend=dict(orientation="h", y=1.02, yanchor="bottom"),
        xaxis=dict(title="Size (bp)", range=[low, high]),
        yaxis=dict(title="Height", rangemode="tozero", fixedrange=True),
        clickmode="event+select",
        dragmode="zoom",
    )
    add_bins(fig, marker, low, high)
    return fig

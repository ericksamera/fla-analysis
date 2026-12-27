import pandas as pd
import plotly.graph_objects as go

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.review import CHECK, FAILED
from interface.colors import TO_CHECK, dye_color

MOST_BIN_LABELS = 24
UNCALLED = "rgba(128, 128, 128, 0.5)"


def make_bin_figure(
    peaks: pd.DataFrame,
    marker: MarkerConfig,
    config: GlobalConfig,
    dark: bool = False,
) -> go.Figure:
    """Each dot is one peak in one sample. Dots carry their sample as customdata."""
    waiting = peaks["status"].isin([CHECK, FAILED])
    members = {
        "Called": peaks["called"] & ~waiting,
        "To check": peaks["called"] & waiting,
        "Not called": ~peaks["called"],
    }
    color = dye_color(marker.channel, dark)
    groups = {
        "Called": dict(color=color, size=10, symbol="circle"),
        "To check": dict(color=TO_CHECK, size=10, symbol="diamond"),
        "Not called": dict(color=UNCALLED, size=6, symbol="x"),
    }
    fig = go.Figure()
    for name, style in groups.items():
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
        height=360,
        margin=dict(t=10, b=10, l=10, r=10),
        legend=dict(orientation="h", y=1.02, yanchor="bottom"),
        xaxis=dict(title="Size (bp)", range=[low, high]),
        yaxis=dict(title="Height", rangemode="tozero", fixedrange=True),
        clickmode="event+select",
        dragmode="zoom",
    )
    add_bins(fig, marker, low, high)
    return fig


def add_bins(fig: go.Figure, marker: MarkerConfig, low: float, high: float) -> None:
    """Draw a line at each bin and label the axis with allele names."""
    ladder = marker.active_ladder
    if ladder is None:
        return
    bins = ladder.bins_between(low, high)
    every = len(bins) // MOST_BIN_LABELS + 1
    fig.update_xaxes(
        title="Allele",
        tickmode="array",
        tickvals=list(bins.values()),
        ticktext=[str(name) if i % every == 0 else "" for i, name in enumerate(bins)],
        showgrid=True,
        gridcolor="rgba(128, 128, 128, 0.25)",
    )

"""One marker in two samples, one above the other."""

import plotly.graph_objects as go
from plotly.subplots import make_subplots

from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.models.sample import Sample
from interface.colors import dye_color


def plot_compared(
    samples: list[Sample],
    titles: list[str],
    marker: MarkerConfig,
    config: GlobalConfig,
    dark: bool = False,
) -> go.Figure:
    low, high = reading_range(marker, config)
    fig = make_subplots(
        rows=len(samples),
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.14,
        subplot_titles=titles,
    )
    for row, sample in enumerate(samples, 1):
        if sample.trace is None:
            continue
        sizes, signal = sample.trace.cut(marker.channel, low, high)
        fig.add_scatter(
            x=sizes,
            y=signal,
            mode="lines",
            line=dict(color=dye_color(marker.channel, dark), width=1.5),
            hovertemplate="%{x:.1f} bp, %{y:,.0f}<extra></extra>",
            showlegend=False,
            row=row,
            col=1,
        )
        # Never closer than the minimum height, or noise would look like peaks.
        top = max(float(signal.max(initial=0)), config.min_peak_height)
        fig.update_yaxes(range=[-0.03 * top, 1.08 * top], row=row, col=1)
    # Titles start at the left edge, like the ones around the figure.
    fig.update_annotations(x=0, xanchor="left", font_size=14)
    if marker.active_ladder:
        for size in marker.active_ladder.bins_between(low, high).values():
            fig.add_vline(
                size,
                line=dict(color="rgba(128, 128, 128, 0.25)", width=1),
                layer="below",
            )
    fig.update_xaxes(showgrid=False, range=[low, high])
    fig.update_xaxes(title="Size (bp)", row=len(samples), col=1)
    fig.update_yaxes(showgrid=False)
    fig.update_layout(height=190 * len(samples), margin=dict(t=30, b=40, l=10, r=10))
    return fig

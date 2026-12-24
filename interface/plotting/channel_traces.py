import numpy as np
import plotly.graph_objects as go

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from fla_pipeline.review import Candidate
from interface.plotting.trace_regions import find_suppressed_regions

COLOR_MAP = {
    "6-FAM": "blue",
    "VIC": "green",
    "NED": "black",
    "PET": "red",
    "LIZ": "orange",
}


MOST_BIN_LABELS = 24


def _get_trace_x(trace, smap):
    if len(smap) == len(trace) and len(smap) > 0:
        return smap, "Size (bp)", True
    return np.arange(len(trace), dtype=float), "Scan index", False


def _add_marker_region(
    fig: go.Figure, marker: MarkerConfig, config: GlobalConfig
) -> None:
    """Shade the range, then the wider one in which peaks are still read."""
    for low, high in (marker.bins, reading_range(marker, config)):
        fig.add_vrect(
            x0=low,
            x1=high,
            fillcolor=COLOR_MAP.get(marker.channel, "gray"),
            opacity=0.05,
            layer="below",
            line_width=0,
        )


def make_total_trace_figure(
    sample: Sample, marker_list: list[MarkerConfig], config: GlobalConfig
) -> go.Figure:
    data = sample.trace
    if data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    smap = data.smap
    channels = data.channels
    peaks = sample.peaks or {}

    fig = go.Figure()
    first_trace = next(iter(channels.values()), np.array([]))
    _, xaxis_title, has_size_map = _get_trace_x(first_trace, smap)

    # Bin and tolerance overlays
    if marker_list and has_size_map:
        y_max = _get_max_visible_peak_in_regions(peaks, marker_list, config)
        if y_max > 0:
            fig.update_yaxes(range=[0, y_max * 1.1])
        for marker in marker_list:
            _add_marker_region(fig, marker, config)

    # Channel traces and peaks
    for ch, trace in channels.items():
        color = COLOR_MAP.get(ch, "gray")
        x, _, _ = _get_trace_x(trace, smap)
        fig.add_trace(
            go.Scatter(
                x=x,
                y=trace,
                mode="lines",
                name=f"{ch} trace",
                line=dict(color=color),
                hoverinfo="skip",
            )
        )

        if ch != "LIZ" and ch in peaks and has_size_map:
            fig.add_trace(
                go.Scatter(
                    x=[p.position for p in peaks[ch]],
                    y=[p.intensity for p in peaks[ch]],
                    mode="markers",
                    name=f"{ch}",
                    marker=dict(color=color, size=6),
                    showlegend=False,
                    hovertemplate="Size: %{x} bp<br>Height: %{y}",
                )
            )

    fig.update_layout(
        title="Electropherogram Trace",
        xaxis_title=xaxis_title,
        yaxis_title="Intensity",
        margin=dict(t=30, b=30),
        height=400,
        legend_title="Channels",
        dragmode="zoom",
    )
    return fig


def make_per_channel_figure(
    ch: str, sample: Sample, marker_list: list[MarkerConfig], config: GlobalConfig
) -> go.Figure:
    data = sample.trace
    if data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    smap = data.smap
    if ch not in data.channels:
        raise ValueError(f"Sample '{sample.sample_id}' has no channel '{ch}'.")
    trace = data.channels[ch]
    peaks = (sample.peaks or {}).get(ch, [])
    min_height = config.min_peak_height
    suppressed = (sample.suppressed_peaks or {}).get(ch, [])

    fig = go.Figure()
    x, xaxis_title, has_size_map = _get_trace_x(trace, smap)
    gray_regions = (
        find_suppressed_regions(smap, trace, suppressed) if has_size_map else []
    )

    # Trace segments
    last_idx = 0
    for i, (left, right) in enumerate(gray_regions):
        if left > last_idx:
            fig.add_trace(
                go.Scatter(
                    x=x[last_idx:left],
                    y=trace[last_idx:left],
                    mode="lines",
                    line=dict(color=COLOR_MAP.get(ch, "gray")),
                    hoverinfo="skip",
                    showlegend=(i == 0),
                    name=f"{ch}",
                )
            )
        fig.add_trace(
            go.Scatter(
                x=x[left:right],
                y=trace[left:right],
                mode="lines",
                line=dict(color="gray", dash="dot"),
                hoverinfo="skip",
                showlegend=False,
            )
        )
        last_idx = right

    if last_idx < len(trace):
        fig.add_trace(
            go.Scatter(
                x=x[last_idx:],
                y=trace[last_idx:],
                mode="lines",
                line=dict(color=COLOR_MAP.get(ch, "gray")),
                hoverinfo="skip",
                showlegend=False,
            )
        )

    if marker_list and ch != "LIZ" and has_size_map:
        y_max = _get_max_visible_peak_in_regions(
            sample.peaks or {}, marker_list, config, target_channel=ch
        )
        if y_max > 0:
            fig.update_yaxes(range=[0, y_max * 1.1])
        for marker in marker_list:
            if marker.channel != ch:
                continue
            _add_marker_region(fig, marker, config)

    visible_peaks = (
        peaks if ch == "LIZ" else [p for p in peaks if p.intensity >= min_height]
    )
    if visible_peaks:
        annotations = []
        for p in visible_peaks:
            matched = []
            for m in marker_list:
                if m.channel != ch:
                    continue
                low, high = reading_range(m, config)
                if low <= p.position <= high:
                    matched.append(m.marker)
            marker_note = ", ".join(matched) if matched else "—"
            annotations.append(
                f"Size: {p.position} bp<br>Height: {p.intensity}<br>Marker: {marker_note}"
            )

        fig.add_trace(
            go.Scatter(
                x=[p.position for p in visible_peaks],
                y=[p.intensity for p in visible_peaks],
                mode="markers",
                name=f"({ch})",
                marker=dict(color=COLOR_MAP.get(ch, "gray"), size=6),
                showlegend=False,
                hoverinfo="text",
                text=annotations,
            )
        )

    # Determine x-axis range
    marker_bins = (
        [(m.bins, m.repeat_unit or 1) for m in marker_list if m.channel == ch]
        if has_size_map
        else []
    )
    x_range: list[float]
    if marker_bins:
        min_start = min(bmin for (bmin, _), _ in marker_bins)
        max_end = max(bmax for (_, bmax), _ in marker_bins)
        max_repeat = max(rpt for _, rpt in marker_bins)
        pad = 10 * max_repeat
        x_range = [max(0, min_start - pad), max_end + pad]
    elif peaks and has_size_map:
        peak_positions = [p.position for p in peaks]
        pad = 10
        x_range = [max(0, min(peak_positions) - pad), max(peak_positions) + pad]
    elif len(x):
        x_range = [float(x[0]), float(x[-1])]
    else:
        x_range = [0.0, 1.0]

    fig.update_layout(
        xaxis_title=xaxis_title,
        yaxis_title="Intensity",
        height=200,
        margin=dict(t=5, b=5),
        xaxis_range=x_range,
    )
    return fig


def _get_max_visible_peak_in_regions(
    peaks_by_channel: dict[str, list[Peak]],
    marker_list: list[MarkerConfig],
    config: GlobalConfig,
    target_channel: str | None = None,
) -> float:
    heights = [0.0]
    for marker in marker_list:
        if target_channel and marker.channel != target_channel:
            continue
        low, high = reading_range(marker, config)
        heights += [
            p.intensity
            for p in peaks_by_channel.get(marker.channel, [])
            if low <= p.position <= high
        ]
    return max(heights)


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


def make_review_figure(
    sample: Sample,
    marker: MarkerConfig,
    config: GlobalConfig,
    candidates: dict[int, Candidate],
    picks: list[int],
    other_dyes: bool = False,
    zoom: bool = False,
) -> go.Figure:
    """One marker in one sample. Peaks carry their allele name as customdata.

    `zoom` fits the height to the smaller peaks, so tall ones run off the top.
    """
    data = sample.trace
    if data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    config = GlobalConfig(**marker.merged_with_global(config))
    low, high = reading_range(marker, config)
    color = COLOR_MAP.get(marker.channel, "gray")

    def visible(dye: str) -> tuple[np.ndarray, np.ndarray]:
        # Only the visible part of the trace is sent to the browser.
        trace = data.channels.get(dye, np.array([]))
        length = min(len(data.smap), len(trace))
        smap = data.smap[:length]
        inside = (smap >= low) & (smap <= high)
        return smap[inside], trace[:length][inside]

    fig = go.Figure()
    fig.add_vrect(
        x0=marker.bins[0],
        x1=marker.bins[1],
        fillcolor=color,
        opacity=0.05,
        layer="below",
        line_width=0,
    )
    for dye in data.channels if other_dyes else []:
        if dye != marker.channel:
            x, y = visible(dye)
            fig.add_trace(
                go.Scatter(
                    x=x,
                    y=y,
                    mode="lines",
                    name=dye,
                    line=dict(color=COLOR_MAP.get(dye, "gray"), width=1, dash="dot"),
                    opacity=0.6,
                    hoverinfo="skip",
                )
            )
    x, y = visible(marker.channel)
    fig.add_trace(
        go.Scatter(
            x=x,
            y=y,
            mode="lines",
            name=marker.channel,
            line=dict(color=color),
            hoverinfo="skip",
        )
    )

    heights = sorted(c.intensity for c in candidates.values())
    top = max([*heights, y.max(initial=0.0), 100.0])
    if zoom and len(heights) > 1:
        top = max(heights[-1] * 0.25, 100.0)
    sizes = list(candidates)
    colors = ["gray" if candidates[s].ignored else color for s in sizes]
    fig.add_trace(
        go.Scatter(
            x=[candidates[s].position for s in sizes],
            # Peaks taller than the view stay clickable at its top edge.
            y=[min(candidates[s].intensity, top) for s in sizes],
            customdata=sizes,
            mode="markers+text",
            text=[f"<b>{s}</b>" if s in picks else str(s) for s in sizes],
            textposition="top center",
            marker=dict(
                size=[16 if s in picks else 12 for s in sizes],
                color=[c if s in picks else "white" for s, c in zip(sizes, colors)],
                line=dict(color=colors, width=2),
            ),
            hovertext=[
                f"{s} · measured {c.position:.2f} bp · height {c.intensity:,.0f}"
                + (f"<br>Not used: {c.ignored}" if c.ignored else "")
                for s, c in candidates.items()
            ],
            hoverinfo="text",
            showlegend=False,
        )
    )
    if config.min_peak_height < top:
        fig.add_hline(
            y=config.min_peak_height, line=dict(color="gray", width=1, dash="dash")
        )
    fig.update_layout(
        height=360,
        margin=dict(t=10, b=10, l=10, r=10),
        showlegend=other_dyes,
        legend=dict(orientation="h", y=1.02, yanchor="bottom"),
        xaxis=dict(title="Size (bp)", range=[low, high], fixedrange=True),
        yaxis=dict(title="Height", range=[0, top * 1.18], fixedrange=True),
        clickmode="event+select",
        dragmode=False,
    )
    add_bins(fig, marker, low, high)
    return fig

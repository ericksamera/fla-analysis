import numpy as np
import plotly.graph_objects as go

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from interface.plotting.trace_regions import find_suppressed_regions

COLOR_MAP = {
    "6-FAM": "blue",
    "VIC": "green",
    "NED": "black",
    "PET": "red",
    "LIZ": "orange",
}


def _get_trace_x(trace, smap):
    if len(smap) == len(trace) and len(smap) > 0:
        return smap, "Size (bp)", True
    return np.arange(len(trace), dtype=float), "Scan index", False


def _tolerated_range(marker: MarkerConfig, config: GlobalConfig) -> tuple[int, int]:
    tolerance = config.bin_tolerance * (marker.repeat_unit or 1)
    return marker.bins[0] - tolerance, marker.bins[1] + tolerance


def _add_marker_region(
    fig: go.Figure, marker: MarkerConfig, config: GlobalConfig
) -> None:
    """Shade the bins, then the wider range that includes the tolerance."""
    for low, high in (marker.bins, _tolerated_range(marker, config)):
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
    fsa_data = sample.fsa_data
    if fsa_data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    smap = fsa_data["smap"]
    channels = fsa_data["channels"]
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
    fsa_data = sample.fsa_data
    if fsa_data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    smap = fsa_data["smap"]
    if ch not in fsa_data["channels"]:
        raise ValueError(f"Sample '{sample.sample_id}' has no channel '{ch}'.")
    trace = fsa_data["channels"][ch]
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
                low, high = _tolerated_range(m, config)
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
        low, high = _tolerated_range(marker, config)
        heights += [
            p.intensity
            for p in peaks_by_channel.get(marker.channel, [])
            if low <= p.position <= high
        ]
    return max(heights)


def make_review_figure(
    sample: Sample,
    marker: MarkerConfig,
    config: GlobalConfig,
    candidates: dict[int, Peak],
    picks: list[int],
) -> go.Figure:
    """One marker in one sample. Peaks carry their allele size as customdata."""
    fsa_data = sample.fsa_data
    if fsa_data is None:
        raise ValueError(f"Sample '{sample.sample_id}' has no FSA trace data.")
    smap = fsa_data["smap"]
    trace = fsa_data["channels"].get(marker.channel, np.array([]))
    settings = marker.merged_with_global(config)
    repeat = marker.repeat_unit or 1
    pad = repeat * (settings["bin_extend"] + settings["bin_tolerance"])
    low, high = marker.bins[0] - pad, marker.bins[1] + pad
    color = COLOR_MAP.get(marker.channel, "gray")

    # Only the visible part of the trace is sent to the browser.
    length = min(len(smap), len(trace))
    visible = (smap[:length] >= low) & (smap[:length] <= high)
    x, y = smap[:length][visible], trace[:length][visible]

    fig = go.Figure()
    fig.add_vrect(
        x0=marker.bins[0],
        x1=marker.bins[1],
        fillcolor=color,
        opacity=0.05,
        layer="below",
        line_width=0,
    )
    fig.add_trace(
        go.Scatter(x=x, y=y, mode="lines", line=dict(color=color), hoverinfo="skip")
    )
    sizes = list(candidates)
    fig.add_trace(
        go.Scatter(
            x=[candidates[s].position for s in sizes],
            y=[candidates[s].intensity for s in sizes],
            customdata=sizes,
            mode="markers+text",
            text=[f"<b>{s}</b>" if s in picks else str(s) for s in sizes],
            textposition="top center",
            marker=dict(
                size=[15 if s in picks else 11 for s in sizes],
                color=[color if s in picks else "white" for s in sizes],
                line=dict(color=color, width=2),
            ),
            hovertemplate="%{customdata} bp · height %{y:,.0f}<extra></extra>",
        )
    )
    top = max([*(p.intensity for p in candidates.values()), y.max(initial=0.0), 100.0])
    fig.update_layout(
        height=270,
        margin=dict(t=10, b=10, l=10, r=10),
        showlegend=False,
        xaxis=dict(title="Size (bp)", range=[low, high], fixedrange=True),
        yaxis=dict(title="Height", range=[0, top * 1.18], fixedrange=True),
        clickmode="event+select",
        dragmode=False,
    )
    return fig

"""A map or a tree as a figure for a paper: an SVG with dark text on white.

Plotly can only save a plot in the browser, in the colors and font it has on screen. This
draws the parts that our maps and trees have: points, lines, names and two axes.
"""

import math
from html import escape
from typing import Any

import plotly.graph_objects as go

WIDTH = 900
INK, FAINT, GRID = "#1c1b19", "#5d594f", "#e9e7e1"
FONT = "Arial, Helvetica, sans-serif"
SIZE = 14  # of the text, in px
LEGEND_ROW = 26
SQUARE_ROOT_OF_3 = 1.732


def as_svg(figure: go.Figure) -> str:
    layout = figure.layout
    named = [t for t in figure.data if t.name and t.showlegend is not False]
    rows = _legend(named)
    top = 14 + LEGEND_ROW * len(rows)
    has_rows = layout.yaxis.visible is not False
    left, bottom = (74 if has_rows else 16), 58
    right = 18.0 if has_rows else float(layout.margin.r)
    height = int(layout.height) + LEGEND_ROW * max(0, len(rows) - 1)
    x_low, x_high = _range(figure, "x")
    y_low, y_high = _range(figure, "y")

    def to_x(value: float) -> float:
        return left + (value - x_low) / (x_high - x_low) * (WIDTH - left - right)

    def to_y(value: float) -> float:
        return top + (y_high - value) / (y_high - y_low) * (height - top - bottom)

    parts = [f'<rect width="{WIDTH}" height="{height}" fill="#ffffff"/>']
    for row, entries in enumerate(rows):
        for x, trace in entries:
            line = 22 + row * LEGEND_ROW
            parts.append(_symbol(x, line, 10, trace.marker))
            parts.append(_text(x + 11, line + 5, trace.name))

    base, middle = height - bottom, (left + WIDTH - right) / 2
    grid = layout.xaxis.showgrid is not False
    for value in ticks(x_low, x_high):
        x = to_x(value)
        end = top if grid else base + 5
        parts.append(_line([(x, base), (x, end)], GRID if grid else FAINT))
        parts.append(_text(x, base + 20, f"{value:g}", "middle", FAINT))
    if not grid:
        parts.append(_line([(left, base), (WIDTH - right, base)], FAINT))
    parts.append(_text(middle, height - 12, layout.xaxis.title.text, "middle"))
    if has_rows:
        for value in ticks(y_low, y_high):
            y = to_y(value)
            parts.append(_line([(left, y), (WIDTH - right, y)], GRID))
            parts.append(_text(left - 8, y + 5, f"{value:g}", "end", FAINT))
        turned = f'<g transform="translate(18 {(top + base) / 2:.1f}) rotate(-90)">'
        title = _text(0, 0, layout.yaxis.title.text, "middle")
        parts.append(f"{turned}{title}</g>")

    for trace in figure.data:
        points = [
            None if x is None else (to_x(x), to_y(y)) for x, y in zip(trace.x, trace.y)
        ]
        if "lines" in trace.mode:
            parts += [_line(run, trace.line.color, 1.4) for run in _runs(points)]
        if "markers" not in trace.mode:
            continue
        sizes = trace.marker.size
        letters = trace.textfont.size or SIZE
        for i, point in enumerate(points):
            if point is None:
                continue
            size = sizes if isinstance(sizes, int | float) else sizes[i]
            parts.append(_symbol(*point, size, trace.marker))
            if "text" not in trace.mode:
                continue
            x, y = point
            if trace.textposition == "middle right":
                beside = x + size / 2 + 3, y + letters * 0.35
                parts.append(_text(*beside, trace.text[i].strip(), size=letters))
            else:
                above = x, y - size / 2 - 5
                parts.append(_text(*above, trace.text[i], "middle", size=letters))
    for note in layout.annotations:
        x, y = to_x(note.x) + note.xshift, to_y(note.y) - 3
        parts.append(_text(x - 2, y, note.text, "end", size=note.font.size))
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{height}" '
        f'viewBox="0 0 {WIDTH} {height}" font-family="{FONT}">{"".join(parts)}</svg>'
    )


def ticks(low: float, high: float, most: int = 8) -> list[float]:
    """Round values within a range, 1, 2 or 5 times a power of ten apart."""
    rough = (high - low) / most
    power = 10.0 ** math.floor(math.log10(rough))
    step = next(n * power for n in (1, 2, 5, 10) if n * power >= rough * 0.999)
    first, last = math.ceil(low / step - 1e-9), math.floor(high / step + 1e-9)
    return [round(i * step, 10) + 0.0 for i in range(first, last + 1)]


def _range(figure: go.Figure, axis: str) -> tuple[float, float]:
    """The one that is set, from bottom to top, or one that all points fit in."""
    settings = figure.layout[f"{axis}axis"]
    if settings.range:
        low, high = settings.range
        return float(low), float(high)
    values = [v for trace in figure.data for v in trace[axis] if v is not None]
    low, high = min(values), max(values)
    pad = (high - low) * 0.05 or 0.5
    if settings.rangemode == "tozero":
        return 0.0, high or 1.0
    return low - pad, high + pad


def _legend(traces: list[Any]) -> list[list[tuple[float, Any]]]:
    """Where each group's symbol goes, in as many rows as they need."""
    rows: list[list[tuple[float, Any]]] = []
    x = float(WIDTH)
    for trace in traces:
        wide = 40 + len(trace.name) * SIZE * 0.58
        if x + wide > WIDTH - 10:
            rows.append([])
            x = 24.0
        rows[-1].append((x, trace))
        x += wide
    return rows


def _runs(points: list[Any]) -> list[list[tuple[float, float]]]:
    """Lines are separated by gaps."""
    runs: list[list[tuple[float, float]]] = [[]]
    for point in points:
        if point is None:
            runs.append([])
        else:
            runs[-1].append(point)
    return [run for run in runs if run]


def _line(points: list[tuple[float, float]], color: str, width: float = 1) -> str:
    path = "L".join(f"{x:.1f} {y:.1f}" for x, y in points)
    return f'<path d="M{path}" fill="none" stroke="{color}" stroke-width="{width}"/>'


def _text(
    x: float,
    y: float,
    text: Any,
    anchor: str = "start",
    color: str = INK,
    size: float = SIZE,
) -> str:
    return (
        f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" '
        f'font-size="{size:g}">{escape(str(text or ""))}</text>'
    )


def _symbol(x: float, y: float, size: float, style: Any) -> str:
    r = size / 2
    look = f'fill="{style.color}" fill-opacity="{style.opacity or 1:g}"'
    corners: dict[str, list[tuple[float, float]]] = {
        "diamond": [(0, -1.3), (1.3, 0), (0, 1.3), (-1.3, 0)],
        "square": [(-0.9, -0.9), (0.9, -0.9), (0.9, 0.9), (-0.9, 0.9)],
        "triangle-up": [
            (0, -1.2),
            (1.2 * SQUARE_ROOT_OF_3 / 2, 0.6),
            (-1.2 * SQUARE_ROOT_OF_3 / 2, 0.6),
        ],
    }
    if style.symbol == "x":
        d = r * 0.8
        return (
            f'<path d="M{x - d:.1f} {y - d:.1f}L{x + d:.1f} {y + d:.1f}'
            f'M{x - d:.1f} {y + d:.1f}L{x + d:.1f} {y - d:.1f}" '
            f'stroke="{style.color}" stroke-width="{r * 0.6:.1f}"/>'
        )
    if style.symbol in corners:
        path = "L".join(
            f"{x + a * r:.1f} {y + b * r:.1f}" for a, b in corners[style.symbol]
        )
        return f'<path d="M{path}Z" {look}/>'
    return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r:.1f}" {look}/>'

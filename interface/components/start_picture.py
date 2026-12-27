"""The picture on the start page: a few traces at one marker, and their genotypes."""

from math import exp

from interface.colors import TO_CHECK, dye_color

# As in the example: a sample, and its alleles with their heights (1 is the tallest).
ROWS: tuple[tuple[str, dict[int, float]], ...] = (
    ("North-01", {132: 0.75, 144: 1.0}),
    ("Lake-06", {126: 0.8, 135: 1.0}),
    ("South-03", {132: 0.75, 141: 1.0}),
    ("North-05", {}),
)
BINS = range(123, 148, 3)
LOW, HIGH = 121, 148  # bp
STUTTER = 0.09  # of the allele, one repeat shorter
WIDTH, TRACE, ROW = 640, 430, 84  # px
TOP, PEAK = 30, 54


def _x(size: float) -> float:
    return (size - LOW) / (HIGH - LOW) * TRACE


def _signal(size: float, alleles: dict[int, float]) -> float:
    peaks = [(allele, height) for allele, height in alleles.items()]
    peaks += [(allele - 3, height * STUTTER) for allele, height in peaks]
    return sum(h * exp(-(((size - at) / 0.36) ** 2) / 2) for at, h in peaks)


def _row(name: str, alleles: dict[int, float], base: int, color: str) -> str:
    sizes = [LOW + i * 0.1 for i in range((HIGH - LOW) * 10 + 1)]
    points = " ".join(
        f"{_x(size):.1f},{base - PEAK * _signal(size, alleles):.1f}" for size in sizes
    )
    genotype = "/".join(map(str, alleles)) or "no call"
    about = name if alleles else f"{name}, to check"
    return (
        f'<polygon points="0,{base} {points} {TRACE},{base}" fill="{color}" '
        f'fill-opacity=".25" stroke="{color}" stroke-width="1.6"/>'
        f'<path d="M{TRACE + 10} {base - 24}h12m-4-4l4 4l-4 4" fill="none" '
        'stroke="currentColor" stroke-opacity=".6" stroke-width="1.5"/>'
        f'<text x="{TRACE + 34}" y="{base - 26}" font-size="22" font-weight="600">'
        f"{genotype}</text>"
        f'<text x="{TRACE + 34}" y="{base - 7}" font-size="14" '
        + ('fill-opacity=".7"' if alleles else f'style="fill: {color}"')
        + f">{about}</text>"
    )


def start_picture(dark: bool) -> str:
    """An SVG. As an image it knows nothing of the app, so its text color is set here."""
    blue = dye_color("6-FAM", dark)
    bottom = TOP + ROW * len(ROWS)
    parts = [
        f'<rect x="{_x(size) - 9:.1f}" y="{TOP - 4}" width="18" '
        f'height="{bottom - TOP + 4}" rx="2" fill="{blue}" fill-opacity=".13"/>'
        f'<text x="{_x(size):.1f}" y="{bottom + 20}" text-anchor="middle" '
        f'font-size="13" fill-opacity=".7">{size}</text>'
        for size in BINS
    ]
    for i, (name, alleles) in enumerate(ROWS, 1):
        parts.append(_row(name, alleles, TOP + ROW * i, blue if alleles else TO_CHECK))
    ink = "#fafafa" if dark else "#31333f"
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {WIDTH} {bottom + 28}" '
        f'width="{WIDTH}" height="{bottom + 28}" color="{ink}" fill="{ink}" '
        'font-family="Segoe UI, Helvetica, Arial, sans-serif">'
        '<text x="0" y="16" font-size="13" fill-opacity=".7">Peaks of one marker</text>'
        f'<text x="{TRACE + 34}" y="16" font-size="13" fill-opacity=".7">Genotype'
        f"</text>{''.join(parts)}</svg>"
    )

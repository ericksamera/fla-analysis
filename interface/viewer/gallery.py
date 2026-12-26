"""What the gallery is given to draw: one marker in every sample."""

from typing import Any

import numpy as np

from fla_pipeline import review
from fla_pipeline.analysis.standouts import (
    likely_repeat,
    settings_problem,
    usual_range,
)
from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.models.call import Call, genotype_text, short_text
from fla_pipeline.models.genotype import PEAK_LIST
from fla_pipeline.models.sample import Sample
from fla_pipeline.project import Project
from interface.colors import DYES
from interface.session import called_markers, sample_labels
from interface.viewer.payload import reasons_of, usable_scans

STEP = 0.1  # bp between points, about as fine as the instrument measures
MARGIN = 4  # repeats shown on both sides of the usual alleles
MARGIN_BP = 8  # at least this much
STANDS_OUT = "Stands out"


def gallery_payload(
    project: Project,
    marker_name: str,
    sample_id: str,
    threshold: float,
    can_undo: bool = False,
) -> dict[str, Any]:
    marker = next(m for m in project.markers if m.marker == marker_name)
    every: dict[str, list[Call]] = {name: [] for name in called_markers()}
    for call in project.calls():
        every[call.marker].append(call)
    reasons = {
        m.marker: _reasons(every[m.marker], m, threshold)
        for m in project.markers
        if m.marker in every
    }
    calls = every[marker_name]
    config = GlobalConfig(**marker.merged_with_global(project.config))
    low, high = reading_range(marker, config)
    # Nothing was measured beyond the longest size in the files.
    sizes = [
        float(trace.smap.max())
        for call in calls
        if (trace := project.samples[call.sample_id].trace) and trace.is_sized
    ]
    high = min(high, max([low + 1, *filter(np.isfinite, sizes)])) if sizes else high
    labels = sample_labels(call.sample_id for call in calls)
    grid = np.arange(low, high, STEP)
    rows = []
    for call, why in zip(calls, reasons[marker_name]):
        rows.append(
            {
                "id": call.sample_id,
                "name": labels[call.sample_id],
                "role": call.role,
                "genotype": short_text(call.result, missing="No call"),
                "alleles": call.alleles,
                "group": STANDS_OUT if why else _group(call),
                "why": why,
                "reviewed": bool(call.result.review) and not why,
                # Whether there is something to accept.
                "open": bool(why)
                or not (
                    call.result.review
                    or review.call_status(call.result) == review.EMPTY
                ),
                **_signal(project.samples[call.sample_id], marker, grid),
            }
        )
    ladder = marker.active_ladder
    return {
        "gallery": True,
        "marker": marker_name,
        "markers": [
            {"name": name, "toCheck": sum(map(bool, found))}
            for name, found in reasons.items()
        ],
        "sample": sample_id,
        "dye": marker.channel,
        "dyes": [{"name": dye, "color": color} for dye, color in DYES.items()],
        "ploidy": 1 if project.config.ploidy == 1 else 2,
        "isList": marker.lists_peaks,
        "minHeight": project.config.min_peak_height,
        "from": round(low, 2),
        "to": round(high, 2),
        "step": STEP,
        "usual": _around(_usual(calls, marker), marker, low, high),
        "bins": (
            [{"name": n, "x": x} for n, x in ladder.bins_between(low, high).items()]
            if ladder
            else []
        ),
        "problem": settings_problem(
            marker, (call.alleles for call in calls if not call.role)
        ),
        "groups": _groups(rows),
        "canUndo": can_undo,
    }


def _usual(calls: list[Call], marker: MarkerConfig) -> tuple[int, int] | None:
    if marker.lists_peaks:
        return None
    # Blanks and controls say nothing about what is usual.
    genotypes = (call.alleles for call in calls if not call.role)
    return usual_range(genotypes, marker.repeat_unit)


def _reasons(calls: list[Call], marker: MarkerConfig, threshold: float) -> list[str]:
    usual = _usual(calls, marker)
    return [_why_it_stands_out(call, usual, threshold) for call in calls]


def _why_it_stands_out(
    call: Call, usual: tuple[int, int] | None, threshold: float
) -> str:
    """Why to look at this call first, or nothing if it looks like the others."""
    if call.result.review and not review.automatic_call_changed(call.result):
        return ""
    if usual:
        far = [a for a in dict.fromkeys(call.alleles) if not usual[0] <= a <= usual[1]]
        if far:
            are = "is" if len(far) == 1 else "are"
            return f"{' and '.join(map(str, far))} {are} far from all the others."
    if review.needs_review(call.result, threshold):
        return next(iter(reasons_of(call.result)), "To check")
    return ""


def _group(call: Call) -> str:
    if not call.alleles:
        empty = review.call_status(call.result) == review.EMPTY
        return "Empty blanks" if empty else "No call"
    # Hardly any two peak lists are the same, so they stay together.
    return (
        "Peak lists"
        if call.result.strategy == PEAK_LIST
        else genotype_text(call.alleles)
    )


def _groups(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """What stands out first, then the most common genotypes."""
    found: dict[str, list[dict[str, Any]]] = {}
    for row in rows:
        found.setdefault(row.pop("group"), []).append(row)
    first = found.pop(STANDS_OUT, [])
    # Alike ones side by side, those without a genotype last.
    first.sort(key=lambda row: (not row["alleles"], row["alleles"]))
    ordered = sorted(
        found.items(),
        key=lambda item: (
            not item[1][0]["alleles"],
            -len(item[1]),
            item[1][0]["alleles"],
        ),
    )
    return [
        *([{"title": STANDS_OUT, "odd": True, "samples": first}] if first else []),
        *({"title": t, "odd": False, "samples": group} for t, group in ordered),
    ]


def _around(
    usual: tuple[int, int] | None, marker: MarkerConfig, low: float, high: float
) -> list[float] | None:
    """Where to look, if the usual alleles only take up part of the range."""
    if usual is None:
        return None
    margin = max(MARGIN * likely_repeat(marker.repeat_unit), MARGIN_BP)
    start, end = max(low, usual[0] - margin), min(high, usual[1] + margin)
    return (
        [round(start, 2), round(end, 2)] if end - start < 0.7 * (high - low) else None
    )


def _signal(sample: Sample, marker: MarkerConfig, grid: np.ndarray) -> dict[str, Any]:
    """The trace at evenly spaced sizes, so that sizes are only sent once."""
    trace, dye = sample.trace, marker.channel
    signal = trace.channels.get(dye) if trace else None
    if trace is None or signal is None or len(signal) != len(trace.smap):
        return {"y": [], "peaks": []}
    keep = usable_scans(trace)
    if not keep.any():
        return {"y": [], "peaks": []}
    y = np.interp(grid, trace.smap[keep], np.nan_to_num(signal[keep]), left=0, right=0)
    return {
        "y": y.round().astype(int).tolist(),
        # Detected peaks only, so that a spike does not set the scale.
        "peaks": [
            [round(peak.position, 1), round(peak.intensity)]
            for peak in (sample.peaks or {}).get(dye, [])
            if grid[0] <= peak.position <= grid[-1]
        ],
    }

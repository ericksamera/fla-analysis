"""What a comparison of traces is given to draw: one marker in a few samples."""

from typing import Any

import numpy as np

from fla_pipeline.analysis.alleles import peaks_by_allele
from fla_pipeline.analysis.standouts import where_to_look
from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.project import Project
from interface.colors import dye_color


def traces_payload(
    project: Project, titles: dict[str, str], marker: MarkerConfig
) -> dict[str, Any]:
    """The samples in `titles`, one above the other."""
    low, high = reading_range(marker, project.config)
    rows: list[dict[str, Any]] = []
    alleles: list[int] = []
    for sample_id, title in titles.items():
        sample = project.samples[sample_id]
        result = (sample.marker_results or {}).get(marker.marker)
        called = result.alleles if result else []
        alleles += called
        peaks = peaks_by_allele(project, sample_id, marker)
        rows.append(
            {
                "title": title,
                "peaks": [
                    {"name": name, "x": peak.position, "height": peak.intensity}
                    for name, peak in sorted(peaks.items())
                    if name in called
                ],
            }
        )
    usual = project.usual_alleles(marker)
    low, high = where_to_look(marker, usual, low, high, alleles) or (low, high)
    for sample_id, row in zip(titles, rows):
        trace = project.samples[sample_id].trace
        sizes, signal = (
            trace.cut(marker.channel, low, high) if trace else (np.zeros(0),) * 2
        )
        row["x"] = sizes.round(2).tolist()
        row["y"] = signal.round().tolist()
    ladder = marker.active_ladder
    bins = ladder.bins_between(low, high) if ladder else {}
    return {
        "kind": "traces",
        "color": dye_color(marker.channel),
        "onDark": dye_color(marker.channel, dark=True),
        "range": [low, high],
        # Never closer than this, or noise would look like peaks.
        "minHeight": project.config.min_peak_height,
        "bins": [{"name": name, "x": x} for name, x in bins.items()],
        "rows": rows,
    }

"""What the plot of a marker's peaks and bins is given to draw."""

from typing import Any

import numpy as np
import pandas as pd

from fla_pipeline.analysis.standouts import where_to_look
from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.peak_binner import bin_reach, reading_range
from fla_pipeline.models.call import short_text
from fla_pipeline.project import Project
from fla_pipeline.review import CHECK, FAILED
from interface.colors import TO_CHECK, dye_color

MOST_POINTS = 240  # of the small trace in a card, about one for each px
CALLED, UNSURE, OTHER = "called", "check", "other"


def bins_payload(
    peaks: pd.DataFrame, marker: MarkerConfig, project: Project
) -> dict[str, Any]:
    """Each row of `peaks`, from `marker_peaks`, is one peak in one sample."""
    low, high = reading_range(marker, project.config)
    ladder = marker.active_ladder
    ids = list(dict.fromkeys(peaks["sample_id"]))
    index = {sample_id: i for i, sample_id in enumerate(ids)}
    called = peaks[peaks["called"]]
    names = dict(zip(peaks["sample_id"], peaks["sample"]))
    usual = project.usual_alleles(marker)
    alleles = called.groupby("sample_id")["allele"].agg(list).to_dict()
    samples = []
    for sample_id in ids:
        near = where_to_look(marker, usual, low, high, alleles.get(sample_id, ()))
        sample = project.samples[sample_id]
        result = (sample.marker_results or {})[marker.marker]
        samples.append(
            {
                "id": sample_id,
                "name": names[sample_id],
                "genotype": short_text(result),
                **small_trace(project, sample_id, marker, *(near or (low, high))),
            }
        )
    waiting = peaks["status"].isin([CHECK, FAILED])
    states = np.where(peaks["called"], np.where(waiting, UNSURE, CALLED), OTHER)
    counts = called.groupby("allele")["sample_id"].nunique().to_dict()
    bins = ladder.bins_between(low, high) if ladder else {}
    return {
        "kind": "bins",
        "color": dye_color(marker.channel),
        "onDark": dye_color(marker.channel, dark=True),
        "unsure": TO_CHECK,
        "range": [low, high],
        "usual": where_to_look(marker, usual, low, high),
        "reach": bin_reach(marker),
        "bins": [
            {"name": name, "x": x, "samples": counts.get(name, 0)}
            for name, x in bins.items()
        ],
        "samples": samples,
        "peaks": [
            {
                "sample": index[sample_id],
                "x": round(size, 2),
                "height": round(height),
                "allele": allele,
                "state": str(state),
            }
            for sample_id, size, height, allele, state in zip(
                peaks["sample_id"],
                peaks["size"],
                peaks["height"],
                peaks["allele"],
                states,
            )
        ],
    }


def small_trace(
    project: Project, sample_id: str, marker: MarkerConfig, low: float, high: float
) -> dict[str, Any]:
    """One sample's signal between two sizes, in few points that keep every peak."""
    trace = project.samples[sample_id].trace
    sizes, signal = (
        trace.cut(marker.channel, low, high) if trace else (np.zeros(0),) * 2
    )
    if len(sizes) > 1:
        low, high = float(sizes[0]), float(sizes[-1])
        # The tallest signal near each of the evenly spaced points.
        spots = np.linspace(low, high, MOST_POINTS)
        near = np.round((sizes - low) / (high - low) * (MOST_POINTS - 1)).astype(int)
        heights = np.interp(spots, sizes, signal)
        np.maximum.at(heights, near, signal)
        signal = heights
    return {"from": low, "to": high, "y": np.maximum(signal, 0).round().tolist()}

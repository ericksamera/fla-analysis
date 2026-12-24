"""Every peak of one marker across all samples, to check its bins."""

import pandas as pd

from fla_pipeline import review
from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import allele_name, name_peaks
from fla_pipeline.pipeline import own_peaks
from fla_pipeline.project import Project

PEAK_COLUMNS = ["sample_id", "sample", "size", "height", "allele", "called", "status"]


def marker_peaks(
    project: Project,
    marker: MarkerConfig,
    threshold: float = review.DEFAULT_REVIEW_THRESHOLD,
) -> pd.DataFrame:
    config = GlobalConfig(**marker.merged_with_global(project.config))
    rows = []
    for call in project.calls():
        if call.marker != marker.marker:
            continue
        detected = project.samples[call.sample_id].peaks or {}
        peaks = own_peaks(detected, marker, project.markers)
        status = review.call_status(call.result, threshold)
        for name, peak in name_peaks(peaks, marker, config).items():
            rows.append(
                (
                    call.sample_id,
                    call.sample_name,
                    peak.position,
                    peak.intensity,
                    name,
                    name in call.alleles,
                    status,
                )
            )
    return pd.DataFrame(rows, columns=PEAK_COLUMNS)


def allele_summary(peaks: pd.DataFrame, marker: MarkerConfig) -> pd.DataFrame:
    """One row per called allele: how often it was seen and how tightly it sits."""
    rows = []
    for allele, group in peaks[peaks["called"]].groupby("allele"):
        middle = float(group["size"].median())
        rows.append(
            {
                "Allele": allele,
                "Samples": len(group),
                "Typical size": round(middle, 2),
                "Spread (bp)": round(
                    float(group["size"].max() - group["size"].min()), 2
                ),
                "On a bin": allele_name(middle, marker)[1],
            }
        )
    return pd.DataFrame(rows)

"""Every peak of one marker across all samples, to check its bins."""

import pandas as pd

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.core.peak_binner import STRONG, allele_name, name_peaks, split_peaks
from fla_pipeline.models.peak import Peak
from fla_pipeline.pipeline import own_peaks
from fla_pipeline.pools import markers_in
from fla_pipeline.project import Project

PEAK_COLUMNS = ["sample_id", "sample", "size", "height", "allele", "called", "status"]


def peaks_by_allele(
    project: Project, sample_id: str, marker: MarkerConfig
) -> dict[int, Peak]:
    """The peaks of one sample that this marker reads, by the allele each would be."""
    sample = project.samples[sample_id]
    markers = markers_in(project.markers, sample.pool)
    peaks = own_peaks(sample.peaks or {}, marker, markers)
    return name_peaks(peaks, marker, project.config)


def marker_peaks(
    project: Project,
    marker: MarkerConfig,
    threshold: float = review.DEFAULT_REVIEW_THRESHOLD,
) -> pd.DataFrame:
    rows = []
    for call in project.calls():
        if call.marker != marker.marker:
            continue
        status = review.call_status(call.result, threshold)
        for name, peak in peaks_by_allele(project, call.sample_id, marker).items():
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
                "Typical size (bp)": round(middle, 2),
                "Spread (bp)": round(
                    float(group["size"].max() - group["size"].min()), 2
                ),
                "On a bin": allele_name(middle, marker)[1],
            }
        )
    return pd.DataFrame(rows)


def split_samples(project: Project, marker: MarkerConfig) -> int:
    """Samples whose tallest peak has another one right beside it."""
    return sum(
        split_peaks(
            own_peaks(
                sample.peaks or {}, marker, markers_in(project.markers, sample.pool)
            ),
            marker,
            project.config,
            STRONG,
        )
        is not None
        for sample in project.samples.values()
        if marker.pool in ("", sample.pool)
    )

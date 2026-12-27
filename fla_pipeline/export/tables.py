import pandas as pd

from fla_pipeline import review
from fla_pipeline.config import MarkerConfig
from fla_pipeline.models.call import Call, genotype_text
from fla_pipeline.models.sample import Sample
from fla_pipeline.pools import markers_in


def review_table(
    calls: list[Call], threshold: float = review.DEFAULT_REVIEW_THRESHOLD
) -> pd.DataFrame:
    """Final genotypes beside the automatic calls and who reviewed them."""
    rows = []
    for call in calls:
        result = call.result
        decision = result.review or {}
        rows.append(
            {
                "Sample ID": call.sample_id,
                "Sample Name": call.sample_name,
                "Population": call.population,
                "Role": call.role,
                "Marker": call.marker,
                "Genotype": genotype_text(result.alleles, ""),
                "Status": review.call_status(result, threshold),
                "Automatic Genotype": genotype_text(
                    review.automatic_alleles(result), ""
                ),
                "Automatic Confidence": review.automatic_confidence(result),
                "Reviewer": decision.get("reviewer", ""),
                "Reviewed At (UTC)": decision.get("time", ""),
                "Reason": decision.get("note", ""),
                "Notes": " ".join(result.qc_flags),
            }
        )
    return pd.DataFrame(rows)


def markers_at(size: float, dye: str, markers: list[MarkerConfig]) -> str:
    """The marker whose range holds a peak, if any."""
    return ", ".join(
        m.marker
        for m in markers
        if m.channel == dye and m.bins[0] - 0.5 <= size <= m.bins[1] + 0.5
    )


def peak_table(samples: list[Sample], markers: list[MarkerConfig]) -> pd.DataFrame:
    """Every peak above the minimum height. Needs no markers."""
    rows = [
        {
            "Sample ID": sample.sample_id,
            "Sample Name": sample.name,
            "Dye": dye,
            "Size (bp)": peak.position,
            "Size Shift (bp)": sample.trace.size_shift if sample.trace else 0.0,
            "Height": round(peak.intensity),
            "Saturated": peak.saturated,
            "Marker": markers_at(peak.position, dye, markers_in(markers, sample.pool)),
        }
        for sample in samples
        for dye, peaks in (sample.peaks or {}).items()
        if dye != "LIZ"
        for peak in peaks
    ]
    columns = ["Sample ID", "Sample Name", "Dye", "Size (bp)"]
    return pd.DataFrame(
        rows, columns=[*columns, "Size Shift (bp)", "Height", "Saturated", "Marker"]
    )

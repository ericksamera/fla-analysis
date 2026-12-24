import pandas as pd

from fla_pipeline import review
from fla_pipeline.models.sample import Sample


def build_genotype_results_df(samples: dict[str, Sample]) -> pd.DataFrame:
    rows = []

    for sample in samples.values():
        sample_name = sample.name
        for marker, genotype in (sample.marker_results or {}).items():
            rows.append(
                {
                    "sample_uid": sample.sample_uid,
                    "sample_id": sample.sample_id,
                    "Sample Name": sample_name,
                    "Marker": marker,
                    "Genotype": "/".join(map(str, genotype.alleles)),
                    "Confidence": genotype.confidence,
                    "QC Flags": "; ".join(genotype.qc_flags),
                }
            )

    return pd.DataFrame(
        rows,
        columns=[
            "sample_uid",
            "sample_id",
            "Sample Name",
            "Marker",
            "Genotype",
            "Confidence",
            "QC Flags",
        ],
    )


def build_review_export_df(
    samples: dict[str, Sample], threshold: float = review.DEFAULT_REVIEW_THRESHOLD
) -> pd.DataFrame:
    """Final genotypes beside the automatic calls and who reviewed them."""
    rows = []
    for sample in samples.values():
        for marker, result in (sample.marker_results or {}).items():
            decision = result.review or {}
            rows.append(
                {
                    "Sample ID": sample.sample_id,
                    "Sample Name": sample.name,
                    "Population": sample.population,
                    "Marker": marker,
                    "Genotype": "/".join(map(str, result.alleles)),
                    "Status": review.call_status(result, threshold),
                    "Automatic Genotype": "/".join(
                        map(str, review.automatic_alleles(result))
                    ),
                    "Automatic Confidence": review.automatic_confidence(result),
                    "Reviewer": decision.get("reviewer", ""),
                    "Reviewed At (UTC)": decision.get("time", ""),
                    "Reason": decision.get("note", ""),
                    "Notes": " ".join(result.qc_flags),
                }
            )
    return pd.DataFrame(rows)

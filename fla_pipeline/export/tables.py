import pandas as pd

from fla_pipeline import review
from fla_pipeline.models.call import Call, genotype_text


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

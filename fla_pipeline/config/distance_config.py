from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, field_validator

SampleMetric = Literal["bruvo", "shared_alleles"]
PopulationMetric = Literal["nei_1983", "nei_1972", "fst"]
TreeMethod = Literal["nj", "upgma"]

# Names in older projects. "nei" compared two samples by the alleles they share.
OLD_METRICS = {"nei": "shared_alleles", "allele_match": "shared_alleles"}
NEVER_WORKED = {"da", "dst", "fst", "dsw", "dmu2", "gst", "gst_star", "jost_d"}


class DistanceConfig(BaseModel):
    model_config = ConfigDict(validate_assignment=True)

    metric: SampleMetric = "bruvo"  # between samples
    population_metric: PopulationMetric = "nei_1983"
    tree_method: TreeMethod = "nj"
    min_confidence: float = Field(default=0.8, ge=0.0, le=1.0)
    min_sample_count: int = Field(default=2, ge=1)
    # With pools, a sample can lack many markers. Below this share of them, its distances
    # say too little to be shown.
    min_marker_share: float = Field(default=0.5, ge=0.0, le=1.0)
    confidence_filter_enabled: bool = True
    marker_exclusion_enabled: bool = True

    @field_validator("metric", mode="before")
    @classmethod
    def _update_old_names(cls, metric: Any) -> Any:
        if metric in NEVER_WORKED:
            return "bruvo"
        return OLD_METRICS.get(metric, metric)

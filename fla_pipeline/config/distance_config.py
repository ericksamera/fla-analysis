# fla_pipeline/config/distance_config.py

from pydantic import BaseModel, Field
from typing import Literal, Optional


class DistanceConfig(BaseModel):
    # Keep legacy names loadable; DistanceCalculator rejects unregistered metrics.
    metric: Literal[
        "bruvo",
        "nei",
        "da",
        "dst",
        "fst",
        "dsw",
        "dmu2",
        "gst",
        "gst_star",
        "jost_d",
        "allele_match",
        "shared_alleles",
    ] = "bruvo"
    min_confidence: float = Field(default=0.8, ge=0.0, le=1.0)
    min_sample_count: int = Field(default=2, ge=1)
    impute_missing: bool = False
    bias_correction: bool = False
    debug_mode: bool = False
    imputation_strategy: Optional[Literal["mode", "mean"]] = None
    confidence_filter_enabled: bool = True
    marker_exclusion_enabled: bool = True

from typing import Literal

from pydantic import BaseModel, ConfigDict, Field


class DistanceConfig(BaseModel):
    model_config = ConfigDict(validate_assignment=True)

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
    debug_mode: bool = False
    confidence_filter_enabled: bool = True
    marker_exclusion_enabled: bool = True

from typing import Annotated, Literal

from pydantic import BaseModel, ConfigDict, Field

Fraction = Annotated[float, Field(ge=0.0, le=1.0)]
NonNegative = Annotated[float, Field(ge=0.0)]


class GlobalConfig(BaseModel):
    model_config = ConfigDict(validate_assignment=True)

    # Above 2 can be loaded from old projects, but not analyzed.
    ploidy: int = Field(default=2, ge=1)
    min_peak_height: int = Field(default=1000, ge=0)
    # Leftover primers are tall and short, and are never alleles.
    min_peak_position: int = Field(default=50, ge=0)
    relative_peak_threshold: Fraction = 0.3
    # Peaks this many repeats outside the range are still read, but always reviewed.
    bin_extend: int = Field(default=2, ge=0)
    ratio_weight: NonNegative = 1.0
    stutter_weight: NonNegative = 1.0
    stutter_ratio_threshold: Fraction = 0.85
    stutter_tolerance: NonNegative = 0.5
    instrument_saturation_value: float = Field(default=30_000, gt=0)
    qc_confidence_scale: NonNegative = 0.75
    # Each name is registered in fla_pipeline/calling/callers.py.
    diploid_strategy: Literal[
        "probabilistic", "strict_stutter", "lenient_ratio", "haploid"
    ] = "probabilistic"
    liz_peak_penalty_ratio: NonNegative = 1.25
    min_genotype_confidence: Fraction = 0.0
    stutter_step_decay: Fraction = 0.5

from pydantic import BaseModel, ConfigDict, Field


class GlobalConfig(BaseModel):
    """What can be changed for a whole project.

    Numbers that nobody should have to change are beside the code that uses them.
    """

    model_config = ConfigDict(validate_assignment=True)

    # Above 2 can be loaded from old projects, but not analyzed.
    ploidy: int = Field(default=2, ge=1)
    min_peak_height: int = Field(default=1000, ge=0)
    # Leftover primers are tall and short, and are never alleles.
    min_peak_position: int = Field(default=50, ge=0)
    # Depends on the instrument. Not in the app: older ones overload at lower signals.
    instrument_saturation_value: float = Field(default=30_000, gt=0)

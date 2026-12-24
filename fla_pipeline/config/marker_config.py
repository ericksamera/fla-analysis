from typing import Any, Literal
from uuid import uuid4

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from fla_pipeline.config.global_config import GlobalConfig


class MarkerConfig(BaseModel):
    model_config = ConfigDict(validate_assignment=True)

    marker: str = Field(min_length=1)
    channel: str = Field(min_length=1)
    repeat_unit: int | None = Field(default=None, gt=0)
    bins: tuple[int, int]
    stutter_direction: Literal["left", "right", "both"] | None = "both"
    overrides: dict[str, Any] | None = None
    binning_enabled: bool = True
    # Identifies the marker within a running session. Excluded from exports so
    # saved marker configs and sessions keep their existing format.
    marker_uid: str = Field(default_factory=lambda: str(uuid4()), exclude=True)

    def merged_with_global(self, global_cfg: GlobalConfig) -> dict[str, Any]:
        return global_cfg.model_dump() | self._known_overrides()

    def _known_overrides(self) -> dict[str, Any]:
        overrides = self.overrides or {}
        return {k: v for k, v in overrides.items() if k in GlobalConfig.model_fields}

    # Checked per field, so a rejected edit leaves the old value in place.
    @field_validator("bins")
    @classmethod
    def _check_bins(cls, bins: tuple[int, int]) -> tuple[int, int]:
        if bins[0] > bins[1]:
            raise ValueError("bins must be in ascending order")
        if bins[0] < 0:
            raise ValueError("bins cannot be negative")
        return bins

    @model_validator(mode="after")
    def _check_marker(self) -> "MarkerConfig":
        if self.binning_enabled and self.repeat_unit is None:
            raise ValueError("repeat_unit is required when binning is enabled")
        GlobalConfig.model_validate(self._known_overrides())
        return self

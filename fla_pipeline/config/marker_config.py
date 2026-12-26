import math
from typing import Any, Literal
from uuid import uuid4

from pydantic import BaseModel, ConfigDict, Field, field_validator, model_validator

from fla_pipeline.config.global_config import GlobalConfig


class Ladder(BaseModel):
    """Where a marker's alleles sit, and what each one is called.

    Measured sizes rarely land on whole numbers or step by exactly one repeat, so
    positions are learned from the data. Names always step by whole repeats.
    """

    position: float  # measured size of one bin
    name: int  # allele name of that bin
    step: float = Field(gt=0)  # measured distance between bins
    repeat_unit: int = Field(gt=0)
    fixed: bool = False  # set by hand, so never relearned

    def bin_of(self, size: float) -> tuple[int, float]:
        """The nearest bin's name, and how far `size` is from its center."""
        steps = round((size - self.position) / self.step)
        offset = size - (self.position + steps * self.step)
        return self.name + steps * self.repeat_unit, offset

    def bins_between(self, low: float, high: float) -> dict[int, float]:
        """Name and measured position of every bin in a range."""
        first = math.ceil((low - self.position) / self.step)
        last = math.floor((high - self.position) / self.step)
        return {
            self.name + k * self.repeat_unit: self.position + k * self.step
            for k in range(first, last + 1)
        }


class Side(BaseModel):
    """Stutter on one side of an allele, as a share of its height."""

    typical: float = Field(ge=0)
    most: float = Field(ge=0)  # anything taller is unusual
    alleles: int = Field(ge=0)  # how many it was learned from


class Stutter(BaseModel):
    """How much a marker stutters, learned from the samples."""

    repeat_unit: int = Field(gt=0)
    shorter: Side  # one repeat shorter than the allele
    longer: Side


SplitPeaks = Literal["check", "longer", "separate"]


class MarkerConfig(BaseModel):
    model_config = ConfigDict(validate_assignment=True)

    marker: str = Field(min_length=1)
    channel: str = Field(min_length=1)
    repeat_unit: int | None = Field(default=None, gt=0)
    bins: tuple[int, int]
    stutter_direction: Literal["left", "right", "both"] | None = "both"
    overrides: dict[str, Any] | None = None
    binning_enabled: bool = True
    ladder: Ladder | None = None  # learned when genotypes are called
    stutter: Stutter | None = None  # learned too
    # "peaks" lists every peak that is present, for markers that show more alleles
    # than a genotype can hold: polyploids, or a repeat with copies all over the genome.
    read_as: Literal["genotype", "peaks"] = "genotype"
    # PCR adds an extra base to some copies, which splits one allele into two peaks 1 bp
    # apart. "check" asks a person each time, "longer" reads both as the longer one, and
    # "separate" as two alleles.
    split_peaks: SplitPeaks = "check"
    in_results: bool = True  # still called and shown if not
    pool: str = ""  # only looked for in files of this pool; empty for all files
    most_alleles: int | None = Field(default=None, gt=0)  # only for a peak list
    # Identifies the marker within a running session. Excluded from exports so
    # saved marker configs and sessions keep their existing format.
    marker_uid: str = Field(default_factory=lambda: str(uuid4()), exclude=True)

    @property
    def lists_peaks(self) -> bool:
        return self.read_as == "peaks"

    @property
    def reads_longer(self) -> bool:
        """Whether a peak 1 bp short of a bin is that allele without its extra base."""
        return self.split_peaks == "longer" and (self.repeat_unit or 1) > 1

    @property
    def active_ladder(self) -> Ladder | None:
        """The ladder, unless binning is off or it was learned for another repeat."""
        if self.binning_enabled and self.ladder:
            if self.ladder.repeat_unit == self.repeat_unit:
                return self.ladder
        return None

    @property
    def active_stutter(self) -> Stutter | None:
        """What was learned, unless for another repeat, or a limit was set by hand."""
        by_hand = "stutter_ratio_threshold" in (self.overrides or {})
        if by_hand or not self.stutter or self.stutter.repeat_unit != self.repeat_unit:
            return None
        return self.stutter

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

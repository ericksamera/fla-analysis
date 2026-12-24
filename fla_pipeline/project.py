"""A project: samples, markers and settings, with everything done to them together."""

import json
from dataclasses import dataclass, field, replace
from typing import Any, NamedTuple

from pydantic import BaseModel

from fla_pipeline.analysis.distance import is_usable
from fla_pipeline.config import DistanceConfig, GlobalConfig, MarkerConfig
from fla_pipeline.config.version import __VERSION__
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.pipeline import CALLING_RULES, process_samples
from fla_pipeline.review import automatic_alleles


class CallSettings(BaseModel):
    """A copy of the settings behind the current calls."""

    config: GlobalConfig
    markers: list[MarkerConfig]
    rules: int = 0  # 0 in projects saved before this was recorded

    def match(self, config: GlobalConfig, markers: list[MarkerConfig]) -> bool:
        # Renaming a marker does not change its calls.
        def content(marker: MarkerConfig) -> dict[str, Any]:
            return marker.model_dump(exclude={"marker"})

        return (
            self.rules == CALLING_RULES
            and self.config == config
            and [content(m) for m in self.markers] == [content(m) for m in markers]
        )


class ChangedCall(NamedTuple):
    call: Call
    before: list[int]
    after: list[int]


class ProjectFile(BaseModel):
    """The saved .json file. Samples are checked when they are rebuilt."""

    version: str
    samples: list[dict[str, Any]]
    marker_list: list[MarkerConfig]
    global_config: GlobalConfig
    distance_config: DistanceConfig | None = None
    called_with: CallSettings | None = None


@dataclass
class Project:
    samples: dict[str, Sample] = field(default_factory=dict)  # by sample_id
    markers: list[MarkerConfig] = field(default_factory=list)
    config: GlobalConfig = field(default_factory=GlobalConfig)
    distance_config: DistanceConfig = field(default_factory=DistanceConfig)
    called_with: CallSettings | None = None

    # --- Calling ---

    def call_all(self) -> list[ChangedCall]:
        """Call every sample. Returns automatic genotypes that are now different."""
        before = {
            (c.sample_id, c.marker): automatic_alleles(c.result) for c in self.calls()
        }
        self.markers = process_samples(
            list(self.samples.values()), self.config, self.markers
        )
        self.called_with = CallSettings(
            config=self.config.model_copy(deep=True),
            markers=[m.model_copy(deep=True) for m in self.markers],
            rules=CALLING_RULES,
        )
        return [
            ChangedCall(call, old, automatic_alleles(call.result))
            for call in self.calls()
            if (old := before.get((call.sample_id, call.marker))) is not None
            and old != automatic_alleles(call.result)
        ]

    @property
    def calls_are_outdated(self) -> bool:
        """True if markers, settings or the calling rules changed after the last run."""
        return bool(self.called_samples) and not (
            self.called_with and self.called_with.match(self.config, self.markers)
        )

    @property
    def called_samples(self) -> dict[str, Sample]:
        return {k: s for k, s in self.samples.items() if s.marker_results}

    def calls(self) -> list[Call]:
        """Every call for the current markers. Deleted markers are left out."""
        names = dict.fromkeys(m.marker for m in self.markers)
        return [
            Call(
                sample_id=sample_id,
                sample_name=sample.name,
                population=sample.population,
                marker=name,
                result=sample.marker_results[name],
            )
            for sample_id, sample in self.samples.items()
            for name in names
            if sample.marker_results and name in sample.marker_results
        ]

    def analysis_calls(self) -> list[Call]:
        """The calls every statistic and export uses. Those left out are blank."""
        return [
            (
                call
                if is_usable(call.result, self.distance_config)
                else replace(
                    call,
                    result=GenotypeResult.no_call(call.marker, "", "Left out"),
                )
            )
            for call in self.calls()
        ]

    # --- Markers ---

    def add_marker(self, marker: MarkerConfig | None = None) -> MarkerConfig:
        """Add a marker, or one with default settings and a name not used yet."""
        used = {m.marker for m in self.markers}
        if marker is not None:
            if marker.marker in used:
                raise ValueError(f"Another marker is already called '{marker.marker}'.")
            self.markers.append(marker)
            return marker
        number = len(self.markers) + 1
        while f"Marker{number}" in used:
            number += 1
        marker = MarkerConfig(
            marker=f"Marker{number}", channel="6-FAM", repeat_unit=3, bins=(180, 240)
        )
        self.markers.append(marker)
        return marker

    def remove_marker(self, marker_uid: str) -> None:
        self.markers = [m for m in self.markers if m.marker_uid != marker_uid]

    def rename_marker(self, marker: MarkerConfig, name: str) -> None:
        """Rename a marker, keeping its calls and reviews."""
        if any(m.marker == name for m in self.markers if m is not marker):
            raise ValueError(f"Another marker is already called '{name}'.")
        old, marker.marker = marker.marker, name
        for sample in self.samples.values():
            results = sample.marker_results or {}
            if old in results:
                # A leftover result from a deleted marker of this name is replaced.
                sample.marker_results = {
                    (name if key == old else key): result
                    for key, result in results.items()
                    if key != name
                }
                sample.marker_results[name].marker = name

    # --- Populations ---

    @property
    def populations(self) -> list[str]:
        return sorted({sample.population for sample in self.samples.values()})

    # --- Saving ---

    def to_json(self) -> str:
        return json.dumps(
            {
                "version": __VERSION__,
                "samples": [s.to_dict() for s in self.samples.values()],
                "marker_list": [m.model_dump() for m in self.markers],
                "global_config": self.config.model_dump(),
                "distance_config": self.distance_config.model_dump(),
                "called_with": (
                    self.called_with.model_dump() if self.called_with else None
                ),
            },
            separators=(",", ":"),
        )

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "Project":
        file = ProjectFile.model_validate(data)
        samples = [Sample.from_dict(item) for item in file.samples]
        return Project(
            samples={sample.sample_id: sample for sample in samples},
            markers=file.marker_list,
            config=file.global_config,
            distance_config=file.distance_config or DistanceConfig(),
            called_with=file.called_with,
        )

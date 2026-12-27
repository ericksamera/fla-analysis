"""A project: samples, markers and settings, with everything done to them together."""

import json
from collections.abc import Collection
from dataclasses import dataclass, field, replace
from typing import Any, NamedTuple

from pydantic import BaseModel

from fla_pipeline.analysis.distance import is_usable
from fla_pipeline.analysis.standouts import usual_range
from fla_pipeline.config import DistanceConfig, GlobalConfig, MarkerConfig
from fla_pipeline.config.version import __VERSION__
from fla_pipeline.marker_table import Row
from fla_pipeline.models.call import Call
from fla_pipeline.models.genotype import TOO_MANY, GenotypeResult
from fla_pipeline.models.sample import Sample
from fla_pipeline.pipeline import CALLING_RULES, process_samples
from fla_pipeline.pools import Joined, join_files, pools_from_peaks
from fla_pipeline.repeats import role_text
from fla_pipeline.review import automatic_alleles, reset_review
from fla_pipeline.sample_list import match_list


class CallSettings(BaseModel):
    """A copy of the settings behind the current calls."""

    config: GlobalConfig
    markers: list[MarkerConfig]
    rules: int = 0  # 0 in projects saved before this was recorded

    def match(self, config: GlobalConfig, markers: list[MarkerConfig]) -> bool:
        # Neither its name nor its place in results changes how a marker is called.
        def content(marker: MarkerConfig) -> dict[str, Any]:
            return marker.model_dump(exclude={"marker", "in_results"})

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
    sample_list: dict[str, str] = {}
    name: str = ""


@dataclass
class Project:
    samples: dict[str, Sample] = field(default_factory=dict)  # by sample_id
    markers: list[MarkerConfig] = field(default_factory=list)
    config: GlobalConfig = field(default_factory=GlobalConfig)
    distance_config: DistanceConfig = field(default_factory=DistanceConfig)
    called_with: CallSettings | None = None
    sample_list: dict[str, str] = field(default_factory=dict)  # population by name
    name: str = ""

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
                role=role_text(sample_id, self.samples),
            )
            for sample_id, sample in self.samples.items()
            for name in names
            if sample.marker_results and name in sample.marker_results
        ]

    def calls_of(self, marker: MarkerConfig) -> list[Call]:
        return [call for call in self.calls() if call.marker == marker.marker]

    def usual_alleles(self, marker: MarkerConfig) -> tuple[int, int] | None:
        """The shortest and longest of the usual ones, if there are enough samples."""
        return usual_range(
            (call.alleles for call in self.calls_of(marker) if not call.role),
            marker.repeat_unit,
        )

    def calls_read_as(self, read_as: str) -> list[Call]:
        """Calls of markers read as "genotype", or as "peaks", for use in results."""
        names = {
            m.marker for m in self.markers if m.read_as == read_as and m.in_results
        }
        return [call for call in self.sample_calls() if call.marker in names]

    def sample_calls(self) -> list[Call]:
        """One call of every marker for each sample.

        Repeats, controls and blanks are left out: they would count twice, or belong to
        no population. Files of one sample from different pools become one sample.
        """
        joined = self.joined()
        found: dict[tuple[str, str], Call] = {}
        for call in self.calls():
            if call.role:
                continue
            sample_id = joined.first[call.sample_id]
            key = (sample_id, call.marker)
            # A marker that is in several pools counts once, with its clearest call.
            if key in found and found[key].result.confidence >= call.result.confidence:
                continue
            found[key] = replace(
                call,
                sample_id=sample_id,
                sample_name=self.samples[sample_id].name,
                population=joined.populations[sample_id],
            )
        return list(found.values())

    def analysis_calls(self) -> list[Call]:
        """The genotypes every statistic and export uses. Those left out are blank.

        Peak lists are not genotypes, so they are compared in their own way; see
        analysis/shared_peaks.py.
        """
        return [
            (
                call
                if is_usable(call.result, self.distance_config)
                else replace(
                    call,
                    result=GenotypeResult.no_call(call.marker, "", "Left out"),
                )
            )
            for call in self.calls_read_as("genotype")
        ]

    # --- Markers ---

    def marker_named(self, name: str | None) -> MarkerConfig | None:
        return next((m for m in self.markers if m.marker == name), None)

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
            if old in sample.expected:
                sample.expected[name] = sample.expected.pop(old)

    def use_marker_table(self, rows: list[Row]) -> None:
        """Take over an edited table of markers. Renamed ones keep their calls."""
        renamed = [r for r in rows if r.before and r.before.marker != r.after.marker]
        # Through names nobody uses, because two markers can have swapped names.
        for number, row in enumerate(renamed):
            assert row.before is not None
            self.rename_marker(row.before, f"\0{number}")
        self.markers = [m for m in self.markers if any(row.before is m for row in rows)]
        for row in renamed:
            assert row.before is not None
            self.rename_marker(row.before, row.after.marker)
        self.markers = [row.after for row in rows]

    def read_marker_as(self, marker: MarkerConfig, read_as: str) -> None:
        """Switch between genotypes and peak lists.

        A reviewed genotype says nothing about a list, or the other way around, so
        reviews are undone. Their history is kept.
        """
        marker.read_as = read_as  # type: ignore[assignment]  # checked by pydantic
        for sample in self.samples.values():
            result = (sample.marker_results or {}).get(marker.marker)
            if result:
                reset_review(result)

    def too_many_peaks(self, marker: MarkerConfig) -> tuple[int, int]:
        """Samples with more peaks than a genotype can hold, and all with peaks."""
        results = [call.result for call in self.calls_of(marker)]
        too_many = sum(bool(r.metadata.get(TOO_MANY)) for r in results)
        clear = sum(bool(automatic_alleles(r)) for r in results)
        return too_many, too_many + clear

    def should_list_peaks(self, marker: MarkerConfig) -> bool:
        """Whether one locus can't explain what this marker shows in most samples."""
        too_many, total = self.too_many_peaks(marker)
        return not marker.lists_peaks and too_many >= 2 and 2 * too_many >= total

    # --- Pools ---

    @property
    def pools(self) -> list[str]:
        found = {sample.pool for sample in self.samples.values()}
        return sorted((found | {marker.pool for marker in self.markers}) - {""})

    def joined(self) -> Joined:
        """Which files belong to one sample."""
        left_out = {i for i in self.samples if role_text(i, self.samples)}
        return join_files(self.samples, left_out)

    def suggest_marker_pools(self) -> dict[str, str]:
        has_peaks = {
            (c.sample_id, c.marker)
            for c in self.calls()
            if automatic_alleles(c.result) or c.result.metadata.get(TOO_MANY)
        }
        return pools_from_peaks(self.markers, self.samples, has_peaks)

    # --- Populations ---

    def use_sample_list(self, only: Collection[str] | None = None) -> None:
        """Set populations from the list, for all files or only these."""
        match = match_list(self.sample_list, self.samples, self.pools)
        for sample_id, population in match.populations.items():
            if only is None or sample_id in only:
                self.samples[sample_id].metadata["Population"] = population

    @property
    def populations(self) -> list[str]:
        return sorted({sample.population for sample in self.samples.values()})

    # --- Saving ---

    def to_dict(self, signals: bool = True) -> dict[str, Any]:
        """Everything in the project, or without the large signals of the traces."""
        return {
            "version": __VERSION__,
            "name": self.name,
            "samples": [s.to_dict(signals) for s in self.samples.values()],
            "marker_list": [m.model_dump() for m in self.markers],
            "global_config": self.config.model_dump(),
            "distance_config": self.distance_config.model_dump(),
            "sample_list": self.sample_list,
            "called_with": self.called_with.model_dump() if self.called_with else None,
        }

    def to_json(self) -> str:
        return json.dumps(self.to_dict(), separators=(",", ":"))

    @staticmethod
    def from_dict(data: dict[str, Any]) -> "Project":
        file = ProjectFile.model_validate(data)
        samples = [Sample.from_dict(item) for item in file.samples]
        rules = file.called_with.rules if file.called_with else 0
        if rules < 4 and file.global_config.min_peak_position == 5:
            # The old default, which nobody could change in the app.
            default = GlobalConfig.model_fields["min_peak_position"].default
            file.global_config.min_peak_position = default
        return Project(
            samples={sample.sample_id: sample for sample in samples},
            markers=file.marker_list,
            config=file.global_config,
            distance_config=file.distance_config or DistanceConfig(),
            called_with=file.called_with,
            sample_list=file.sample_list,
            name=file.name,
        )

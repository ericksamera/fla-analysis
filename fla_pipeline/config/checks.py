"""Explain problems in settings that people wrote or edited by hand."""

from collections.abc import Collection, Iterator, Mapping
from typing import Any

from pydantic import ValidationError

from fla_pipeline.config.distance_config import DistanceConfig
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig

# Settings that older versions saved and nothing reads any more. None had an effect.
RETIRED = {
    "intensity_weight",
    "bin_tolerance",
    "impute_missing",
    "bias_correction",
    "imputation_strategy",
    "debug_mode",
}
# Settings that are fixed now, at the value that every version started with. Only
# someone who had changed one needs to know.
FIXED = {
    "relative_peak_threshold": 0.3,
    "bin_extend": 2,
    "ratio_weight": 1.0,
    "stutter_weight": 1.0,
    "stutter_ratio_threshold": 0.85,
    "stutter_tolerance": 0.5,
    "stutter_step_decay": 0.5,
    "qc_confidence_scale": 0.75,
    "liz_peak_penalty_ratio": 1.25,
    "min_genotype_confidence": 0.0,
    "diploid_strategy": ("probabilistic", "haploid"),
    "stutter_direction": ("both", None),
    "confidence_filter_enabled": True,
    "marker_exclusion_enabled": True,
}


def explain(error: ValidationError) -> str:
    """Turn a validation error into one line per problem."""
    lines = []
    for problem in error.errors(include_url=False):
        place = " > ".join(
            str(part + 1) if isinstance(part, int) else str(part)
            for part in problem["loc"]
        )
        message = problem["msg"].removeprefix("Value error, ")
        lines.append(f"{place}: {message}" if place else message)
    return "\n".join(lines)


def _was_changed(name: str, value: Any) -> bool:
    usual = FIXED[name]
    return value not in (usual if isinstance(usual, tuple) else (usual,))


def _ignored(data: Any, known: Collection[str], where: str) -> Iterator[str]:
    """Names that nothing reads, and changed settings that are fixed now."""
    if not isinstance(data, Mapping):
        return
    for name in sorted(set(data) - set(known) - RETIRED):
        if name not in FIXED:
            yield f"{where}: '{name}' is not a known setting and was ignored."
        elif _was_changed(name, data[name]):
            yield (
                f"{where}: '{name}' was set to {data[name]}, but can't be changed any "
                "more. Its usual value is used."
            )


def marker_warnings(markers: Any) -> list[str]:
    """What will not be used in a list of raw marker settings."""
    warnings: list[str] = []
    for number, marker in enumerate(markers if isinstance(markers, list) else [], 1):
        if isinstance(marker, Mapping):
            where = f"Marker {marker.get('marker') or number}"
            warnings += _ignored(
                marker, {*MarkerConfig.model_fields, "overrides"}, where
            )
            warnings += _overrides(marker.get("overrides"), where)
    return warnings


def _overrides(data: Any, where: str) -> Iterator[str]:
    """Settings for one marker, from when it could have its own."""
    yield from _ignored(data, GlobalConfig.model_fields, where)
    if isinstance(data, Mapping):
        for name, field in GlobalConfig.model_fields.items():
            if data.get(name, field.default) != field.default:
                yield (
                    f"{where}: '{name}' was set to {data[name]} for this marker only. "
                    "Now the setting of the project is used."
                )


def project_warnings(project: Mapping[str, Any]) -> list[str]:
    """What will not be used in a raw saved project."""
    return [
        *_ignored(project.get("global_config"), GlobalConfig.model_fields, "Settings"),
        *_ignored(
            project.get("distance_config"),
            DistanceConfig.model_fields,
            "Distance settings",
        ),
        *marker_warnings(project.get("marker_list")),
    ]

"""Explain problems in settings that people wrote or edited by hand."""

from collections.abc import Iterator, Mapping
from typing import Any

from pydantic import BaseModel, ValidationError

from fla_pipeline.config.distance_config import DistanceConfig
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig

# Settings that older versions saved and nothing reads any more.
RETIRED = {
    "intensity_weight",
    "bin_tolerance",
    "impute_missing",
    "bias_correction",
    "imputation_strategy",
    "debug_mode",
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


def _unknown(data: Any, model: type[BaseModel], where: str) -> Iterator[str]:
    if isinstance(data, Mapping):
        for name in sorted(set(data) - set(model.model_fields) - RETIRED):
            yield f"{where}: '{name}' is not a known setting and was ignored."


def marker_warnings(markers: Any) -> list[str]:
    """List misspelled or unknown names in a list of raw marker settings."""
    warnings: list[str] = []
    for number, marker in enumerate(markers if isinstance(markers, list) else [], 1):
        if isinstance(marker, Mapping):
            where = f"Marker {marker.get('marker') or number}"
            warnings += _unknown(marker, MarkerConfig, where)
            warnings += _unknown(
                marker.get("overrides"), GlobalConfig, f"{where} overrides"
            )
    return warnings


def project_warnings(project: Mapping[str, Any]) -> list[str]:
    """List misspelled or unknown names in a raw saved project."""
    return [
        *_unknown(project.get("global_config"), GlobalConfig, "Settings"),
        *_unknown(project.get("distance_config"), DistanceConfig, "Distance settings"),
        *marker_warnings(project.get("marker_list")),
    ]

"""Read and write saved projects (the session .json file)."""

import json
from typing import Any

from pydantic import BaseModel

from fla_pipeline.config import (
    DistanceConfig,
    GlobalConfig,
    MarkerConfig,
)
from fla_pipeline.config.version import __VERSION__
from fla_pipeline.models.sample import Sample


class SessionConfig(BaseModel):
    version: str
    samples: list[dict[str, Any]]
    marker_list: list[MarkerConfig]
    global_config: GlobalConfig
    distance_config: DistanceConfig | None = None

    def load_samples(self) -> dict[str, Sample]:
        samples = [Sample.from_dict(item) for item in self.samples]
        return {sample.sample_id: sample for sample in samples}


def session_json(
    samples: list[Sample],
    markers: list[MarkerConfig],
    config: GlobalConfig,
    distance_config: DistanceConfig | None,
) -> str:
    """Write the session file. These objects are already validated."""
    return json.dumps(
        {
            "version": __VERSION__,
            "samples": [s.to_dict() for s in samples],
            "marker_list": [m.model_dump() for m in markers],
            "global_config": config.model_dump(),
            "distance_config": (
                distance_config.model_dump() if distance_config else None
            ),
        },
        separators=(",", ":"),
    )

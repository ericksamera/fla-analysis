from pydantic import TypeAdapter

from fla_pipeline.config.distance_config import DistanceConfig as DistanceConfig
from fla_pipeline.config.global_config import GlobalConfig as GlobalConfig
from fla_pipeline.config.marker_config import Ladder as Ladder
from fla_pipeline.config.marker_config import MarkerConfig as MarkerConfig

# Validates a whole marker file, so problems name the marker they are in.
MARKER_LIST = TypeAdapter(list[MarkerConfig])

__all__ = ["MARKER_LIST", "DistanceConfig", "GlobalConfig", "Ladder", "MarkerConfig"]

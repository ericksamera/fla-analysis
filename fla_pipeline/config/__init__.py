# fla_pipeline/config/__init__.py

from fla_pipeline.config.distance_config import DistanceConfig as DistanceConfig
from fla_pipeline.config.global_config import GlobalConfig as GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig as MarkerConfig

__all__ = ["DistanceConfig", "GlobalConfig", "MarkerConfig"]

__VERSION__ = "2.1.0"
__COMMENT__ = "implemented Nei's"

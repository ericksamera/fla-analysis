from abc import ABC, abstractmethod

from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.genotype import GenotypeResult


class BaseDistanceMetric(ABC):
    name: str

    def __init__(self, debug: bool = False) -> None:
        self.debug = debug
        self.logs: list[str] = []

    @abstractmethod
    def compute(
        self, geno1: GenotypeResult, geno2: GenotypeResult, marker_cfg: MarkerConfig
    ) -> float | None: ...

    def log(self, msg: str) -> None:
        if self.debug:
            self.logs.append(msg)

    def get_logs(self) -> list[str]:
        return self.logs

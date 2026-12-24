from abc import ABC, abstractmethod

from fla_pipeline.models.call import Call


class ExporterBase(ABC):
    filename: str

    @abstractmethod
    def export(self, calls: list[Call]) -> str:
        """Return the contents of the file."""

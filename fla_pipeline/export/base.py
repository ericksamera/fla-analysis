import re
from abc import ABC, abstractmethod
from dataclasses import dataclass

from fla_pipeline.models.call import Call


class ExporterBase(ABC):
    filename: str
    purpose: str  # what the program is for
    about: str  # what to know about the file

    @abstractmethod
    def export(self, calls: list[Call]) -> str:
        """Return the contents of the file."""


@dataclass(frozen=True)
class GenotypeTable:
    """Calls by sample and marker, as most formats for population genetics need them."""

    markers: list[str]
    ploidy: int
    # Name, population and alleles by marker, with each population's samples together.
    samples: list[tuple[str, str, dict[str, list[int]]]]

    @staticmethod
    def of(calls: list[Call]) -> "GenotypeTable":
        found: dict[tuple[str, str, str], dict[str, list[int]]] = {}
        for call in calls:
            key = (call.population, call.sample_name, call.sample_id)
            found.setdefault(key, {})[call.marker] = call.alleles
        called = [call.alleles for call in calls if call.alleles]
        return GenotypeTable(
            markers=sorted({call.marker for call in calls}),
            ploidy=1 if called and all(len(a) == 1 for a in called) else 2,
            samples=[
                (name, population, alleles)
                for (population, name, _), alleles in sorted(found.items())
            ],
        )

    def row(self, alleles: dict[str, list[int]], missing: int) -> list[list[int]]:
        """A sample's alleles for each marker, filled up with the missing value."""
        return [
            [*alleles.get(marker, []), *[missing] * self.ploidy][: self.ploidy]
            for marker in self.markers
        ]


def plain(name: str) -> str:
    """A name without the spaces and commas that would split it in a text file."""
    return re.sub(r"[\s,;]+", "_", name.strip()) or "_"

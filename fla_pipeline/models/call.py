from dataclasses import dataclass

from fla_pipeline.models.genotype import GenotypeResult


@dataclass(frozen=True)
class Call:
    """One marker in one sample, with what statistics and exports need to know."""

    sample_id: str
    sample_name: str
    population: str
    marker: str
    result: GenotypeResult

    @property
    def alleles(self) -> list[int]:
        return self.result.alleles


def genotype_text(alleles: list[int], missing: str = "no call") -> str:
    return "/".join(map(str, alleles)) or missing

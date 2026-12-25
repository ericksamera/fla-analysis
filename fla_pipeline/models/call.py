from dataclasses import dataclass

from fla_pipeline.models.genotype import PEAK_LIST, GenotypeResult


@dataclass(frozen=True)
class Call:
    """One marker in one sample, with what statistics and exports need to know."""

    sample_id: str
    sample_name: str
    population: str
    marker: str
    result: GenotypeResult
    # Why the sample does not count in results, such as "Blank". Empty if it does.
    role: str = ""

    @property
    def alleles(self) -> list[int]:
        return self.result.alleles


def short_text(result: GenotypeResult, missing: str = "no call") -> str:
    """A genotype, or for a peak list the number of peaks, to fit in a table."""
    if result.strategy != PEAK_LIST or not result.alleles:
        return genotype_text(result.alleles, missing)
    count = len(result.alleles)
    return f"{count} peak{'' if count == 1 else 's'}"


def genotype_text(alleles: list[int], missing: str = "no call") -> str:
    return "/".join(map(str, alleles)) or missing

from itertools import groupby

from fla_pipeline.export.base import ExporterBase, GenotypeTable, plain
from fla_pipeline.models.call import Call


class GenepopExporter(ExporterBase):
    """Genepop: three digits per allele, and "Pop" before each population.

    The format has no place for the names of populations.
    """

    filename = "genepop.txt"
    purpose = "Tests for Hardy-Weinberg and linkage"
    about = "Missing genotypes are 000. Populations are numbered in alphabetical order"

    def export(self, calls: list[Call]) -> str:
        table = GenotypeTable.of(calls)
        code = {
            name: name
            for _, _, found in table.samples
            for a in found.values()
            for name in a
        }
        if max(code, default=0) > 999:  # too long, so number the alleles instead
            code = {name: i for i, name in enumerate(sorted(code), 1)}
        code[0] = 0

        lines = ["FLAre export", *map(plain, table.markers)]
        for _, samples in groupby(table.samples, key=lambda sample: sample[1]):
            lines.append("Pop")
            for name, _, alleles in samples:
                genotypes = [
                    "".join(f"{code[allele]:03d}" for allele in pair)
                    for pair in table.row(alleles, missing=0)
                ]
                lines.append(f"{plain(name)} , {' '.join(genotypes)}")
        return "\n".join(lines) + "\n"

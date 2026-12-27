from fla_pipeline.export.base import ExporterBase, GenotypeTable, plain
from fla_pipeline.models.call import Call

MISSING = -9


class StructureExporter(ExporterBase):
    """STRUCTURE: a line for each copy, so two for each diploid sample."""

    filename = "structure.txt"
    purpose = "Sorts samples into genetic groups"
    about = (
        "In STRUCTURE, choose: missing value -9, a row of marker names, sample names, "
        "and a population for each sample. Populations are numbered in alphabetical "
        "order"
    )

    def export(self, calls: list[Call]) -> str:
        table = GenotypeTable.of(calls)
        populations = sorted({population for _, population, _ in table.samples})
        lines = ["\t".join(map(plain, table.markers))]
        for name, population, alleles in table.samples:
            number = populations.index(population) + 1
            for copy in zip(*table.row(alleles, MISSING)):
                lines.append("\t".join(map(str, [plain(name), number, *copy])))
        return "\n".join(lines) + "\n"

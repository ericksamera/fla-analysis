import csv
import io
from collections import Counter

from fla_pipeline.export.base import ExporterBase, GenotypeTable
from fla_pipeline.models.call import Call


class GenalexExporter(ExporterBase):
    """GenAlEx codominant layout: two columns per marker, or one if haploid."""

    filename = "genalex.csv"
    purpose = "Population genetics inside Excel"
    about = "Missing genotypes are 0"

    def export(self, calls: list[Call]) -> str:
        table = GenotypeTable.of(calls)
        sizes = Counter(population for _, population, _ in table.samples)
        kind = "Haploid" if table.ploidy == 1 else "Codominant"
        extra = [""] * (table.ploidy - 1)

        output = io.StringIO()
        writer = csv.writer(output)
        writer.writerow(
            [len(table.markers), len(table.samples), len(sizes), *sizes.values()]
        )
        writer.writerow([f"GenAlEx {kind} Export", "", "", *sizes])
        writer.writerow(
            ["Sample Name", "Pop", *(c for m in table.markers for c in [m, *extra])]
        )
        for name, population, alleles in table.samples:
            row = table.row(alleles, missing=0)
            writer.writerow([name, population, *(a for pair in row for a in pair)])
        return output.getvalue()

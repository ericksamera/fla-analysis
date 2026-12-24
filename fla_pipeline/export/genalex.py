import csv
import io
from collections import Counter

from fla_pipeline.export.base import ExporterBase
from fla_pipeline.models.call import Call


class GenalexExporter(ExporterBase):
    """GenAlEx codominant layout: two columns per marker, or one if haploid."""

    filename = "genalex.csv"

    def export(self, calls: list[Call]) -> str:
        markers = sorted({call.marker for call in calls})
        alleles = {(c.sample_id, c.marker): c.alleles for c in calls}
        samples = {c.sample_id: (c.population, c.sample_name) for c in calls}
        # GenAlEx needs each population's samples together.
        ordered = sorted(samples.items(), key=lambda item: item[1])
        sizes = Counter(population for _, (population, _) in ordered)

        called = [found for found in alleles.values() if found]
        ploidy = 1 if called and all(len(found) == 1 for found in called) else 2
        title = f"GenAlEx {'Haploid' if ploidy == 1 else 'Codominant'} Export"

        output = io.StringIO()
        writer = csv.writer(output)
        writer.writerow([len(markers), len(samples), len(sizes), *sizes.values()])
        writer.writerow([title, "", "", *sizes])
        writer.writerow(
            [
                "Sample Name",
                "Pop",
                *(cell for m in markers for cell in [m, *[""] * (ploidy - 1)]),
            ]
        )
        for sample_id, (population, name) in ordered:
            row: list[str | int] = [name, population]
            for marker in markers:
                found = alleles.get((sample_id, marker), [])
                row += [*found, *[0] * ploidy][:ploidy]  # 0 means missing
            writer.writerow(row)
        return output.getvalue()

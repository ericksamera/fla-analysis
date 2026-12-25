from fla_pipeline.export.base import ExporterBase
from fla_pipeline.export.genalex import GenalexExporter
from fla_pipeline.export.genepop import GenepopExporter
from fla_pipeline.export.structure import StructureExporter

EXPORTERS: dict[str, ExporterBase] = {
    "GenAlEx": GenalexExporter(),
    "STRUCTURE": StructureExporter(),
    "Genepop": GenepopExporter(),
}

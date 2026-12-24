from fla_pipeline.export.base import ExporterBase
from fla_pipeline.export.genalex import GenalexExporter

EXPORTERS: dict[str, ExporterBase] = {
    "GenAlEx": GenalexExporter(),
}

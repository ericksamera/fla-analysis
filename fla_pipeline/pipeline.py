"""Run peak detection and genotype calling for one sample."""

from dataclasses import dataclass
from typing import Any

from fla_pipeline.calling.callers import get_diploid_caller
from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.fsa_loader import load_fsa
from fla_pipeline.core.peak_binner import bin_peaks
from fla_pipeline.core.peak_detector import detect_peaks
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.review import carry_over_reviews


@dataclass
class PipelineResult:
    peaks: dict[str, list[Peak]]
    suppressed_peaks: dict[str, list[tuple[float, float]]]
    max_liz_intensity: float
    genotypes: dict[str, GenotypeResult]


def call_marker(
    peaks: list[Peak],
    marker: MarkerConfig,
    config: GlobalConfig,
    max_liz_intensity: float = 0.0,
) -> GenotypeResult:
    """Call one marker from all the peaks in its channel."""
    cfg = GlobalConfig(**marker.merged_with_global(config))
    if cfg.ploidy > 2:
        raise NotImplementedError("Polyploid genotype calling is not yet supported.")
    if cfg.ploidy < 1:
        raise ValueError("Invalid ploidy setting.")

    if marker.binning_enabled:
        peaks, bin_flags = bin_peaks(peaks, marker, cfg)
    else:
        bin_flags = ["Binning disabled; using raw peak positions."]

    genotype = get_diploid_caller(cfg.diploid_strategy).call_genotype(
        peaks, marker, cfg, max_liz_intensity=max_liz_intensity
    )
    genotype.qc_flags = bin_flags + genotype.qc_flags

    if genotype.confidence < cfg.min_genotype_confidence:
        genotype.qc_flags.append(
            f"Genotype confidence {genotype.confidence:.2f} below threshold "
            f"({cfg.min_genotype_confidence}). Call suppressed."
        )
        genotype.alleles = []
        genotype.is_valid = False
        genotype.confidence = 0.0
    return genotype


def analyze_trace(
    trace: Trace, config: GlobalConfig, markers: list[MarkerConfig]
) -> PipelineResult:
    """Detect peaks and call every marker. Does not change its inputs."""
    if config.ploidy > 2:
        raise NotImplementedError("Only diploid mode is implemented.")
    peaks, max_liz_intensity, suppressed_peaks = detect_peaks(
        trace.smap, trace.channels, config
    )
    genotypes = {
        marker.marker: call_marker(
            peaks.get(marker.channel, []), marker, config, max_liz_intensity
        )
        for marker in markers
    }
    return PipelineResult(peaks, suppressed_peaks, max_liz_intensity, genotypes)


def _store_peaks(sample: Sample, result: PipelineResult) -> None:
    sample.peaks = result.peaks
    sample.suppressed_peaks = result.suppressed_peaks
    sample.metadata["max_liz_intensity"] = result.max_liz_intensity


def new_sample(sample_id: str, trace: Trace, config: GlobalConfig) -> Sample:
    """Start a sample from its trace, with peaks found but nothing called yet."""
    sample = Sample(sample_id, f"{sample_id}.fsa", trace=trace)
    _store_peaks(sample, analyze_trace(trace, config, markers=[]))
    sample.metadata["Sample Name"] = sample_id.split("_")[0]
    return sample


def process_sample(
    sample: Sample, config: GlobalConfig, markers: list[MarkerConfig]
) -> None:
    """Analyze a sample and store the results on it, keeping manual reviews."""
    # Reuse raw traces, but apply the current detection settings on every run.
    # A saved session may outlive the temporary file used during upload.
    if sample.trace is None:
        sample.trace = load_fsa(sample.file_path)
    result = analyze_trace(sample.trace, config, markers)
    carry_over_reviews(sample.marker_results, result.genotypes)
    _store_peaks(sample, result)
    sample.marker_results = result.genotypes


def run_pipeline(
    file_path: str, config: GlobalConfig, markers: list[MarkerConfig]
) -> dict[str, Any]:
    """Analyze a file and return JSON-ready results for the command line."""
    trace = load_fsa(file_path)
    result = analyze_trace(trace, config, markers)
    return {
        "fsa_data": {"name": trace.name, "smap": trace.smap.tolist()},
        "detected_peaks": {
            channel: [p.to_dict() for p in peaks]
            for channel, peaks in result.peaks.items()
        },
        "marker_results": {
            name: genotype.to_dict() for name, genotype in result.genotypes.items()
        },
        "max_liz_intensity": result.max_liz_intensity,
        "suppressed_peaks": result.suppressed_peaks,
    }

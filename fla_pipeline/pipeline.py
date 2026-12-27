"""Run peak detection, binning and genotype calling."""

from collections.abc import Iterable
from dataclasses import replace
from typing import Any

import numpy as np

from fla_pipeline.analysis.standouts import doubt_far_alleles, usual_range
from fla_pipeline.calling.callers import call_genotype
from fla_pipeline.calling.doubts import reasons_to_check
from fla_pipeline.calling.peak_list import call_peak_list
from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.fsa_loader import load_fsa
from fla_pipeline.core.ladder import learn_ladder, sizes_for_ladder
from fla_pipeline.core.peak_binner import (
    SPLIT_DISTANCE,
    bin_offset,
    bin_peaks,
    full_length,
    name_peaks,
)
from fla_pipeline.core.peak_detector import DetectedPeaks, detect_peaks
from fla_pipeline.core.sizing import settle, shift_onto_bins
from fla_pipeline.core.stutter import learn_stutter, measure
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import Peak, RemovedPeak
from fla_pipeline.models.sample import Sample
from fla_pipeline.models.trace import Trace
from fla_pipeline.pools import markers_in
from fla_pipeline.repeats import check_known, role_text
from fla_pipeline.review import carry_over_reviews

# Raise this when the same trace can give a different genotype than before, so that
# saved projects ask to be called again.
CALLING_RULES = 7

MOST_ALIGNMENT_ROUNDS = 4  # bins and shifts depend on each other


def call_marker(
    peaks: list[Peak],
    marker: MarkerConfig,
    config: GlobalConfig,
    max_liz_intensity: float = 0.0,
    suppressed: Iterable[RemovedPeak] = (),
    small: Iterable[Peak] = (),
) -> GenotypeResult:
    """Call one marker from all the peaks in its channel."""
    if config.ploidy > 2:
        raise NotImplementedError("Polyploid genotype calling is not yet supported.")
    if marker.lists_peaks:
        return call_peak_list([*peaks, *small], marker, config)

    binned = bin_peaks(peaks, marker, config)
    binned.faint += [
        replace(peak, position=float(name))
        for name, peak in name_peaks(small, marker, config).items()
    ]
    genotype = call_genotype(binned.kept, marker, config.ploidy, max_liz_intensity)
    genotype.qc_flags = genotype.qc_flags + binned.flags
    for reason in reasons_to_check(genotype, binned, marker, config, suppressed):
        genotype.add_doubt(reason)
    return genotype


def call_traces(
    traces: list[Trace],
    config: GlobalConfig,
    markers: list[MarkerConfig],
    pools: list[str] | None = None,
) -> tuple[list[MarkerConfig], list[tuple[DetectedPeaks, dict[str, GenotypeResult]]]]:
    """Call every marker in every trace. Also returns the markers with their bins.

    Bins are learned from all traces first, so the same allele gets the same name in
    each. Traces whose sizes are off are moved into line with the others. Each trace is
    only checked for the markers in its pool.
    """
    pools = pools or [""] * len(traces)
    found = [find_peaks(trace, config) for trace in traces]
    markers, shifts = align(found, config, markers, pools)
    for trace, shift in zip(traces, shifts):
        trace.shift_sizes(shift)
    markers = learn_stutters(traces, found, shifts, markers, pools)
    called = []
    for trace, measured, shift, pool in zip(traces, found, shifts, pools):
        peaks = measured.moved(shift)
        genotypes = call_markers(peaks, config, markers_in(markers, pool))
        if shift:
            for genotype in genotypes.values():
                genotype.qc_flags.append(
                    f"All sizes in this sample were moved by {shift:+.2f} bp, to line "
                    "up with the bins of its markers."
                )
        if trace.sizing and trace.sizing.problem:
            for genotype in genotypes.values():
                genotype.add_doubt(f"Check the sizing. {trace.sizing.problem}")
        called.append((peaks, genotypes))
    return markers, called


def align(
    found: list[DetectedPeaks],
    config: GlobalConfig,
    markers: list[MarkerConfig],
    pools: list[str],
) -> tuple[list[MarkerConfig], list[float]]:
    """Fit the bins to the samples and the samples to the bins, until both settle."""
    shifts = [0.0] * len(found)
    for _ in range(MOST_ALIGNMENT_ROUNDS):
        moved = [f.moved(shift).peaks for f, shift in zip(found, shifts)]
        markers = learn_ladders(markers, moved, config, pools)
        previous, shifts = shifts, list(shifts)
        # Pools share no bins, so each settles by itself.
        for pool in set(pools):
            own = markers_in(markers, pool)
            fixed = any(m.active_ladder and m.active_ladder.fixed for m in own)
            files = [i for i, name in enumerate(pools) if name == pool]
            moves = [
                shift_onto_bins(bin_offsets(found[i].peaks, config, own)) for i in files
            ]
            for i, shift in zip(files, settle(moves, fixed)):
                shifts[i] = shift
        if shifts == previous:
            break
    else:
        moved = [f.moved(shift).peaks for f, shift in zip(found, shifts)]
        markers = learn_ladders(markers, moved, config, pools)
    return markers, shifts


def bin_offsets(
    peaks: dict[str, list[Peak]], config: GlobalConfig, markers: list[MarkerConfig]
) -> list[float]:
    """How far one sample's peaks are from the nearest bins, once for each marker."""
    offsets = []
    for marker in markers:
        # Bins 1 bp apart are too close to tell a shift from another allele.
        if marker.active_ladder is None or marker.active_ladder.step < 1.5:
            continue
        sizes = sizes_for_ladder(own_peaks(peaks, marker, markers), marker)
        # One allele with and without +A is off the bins in every sample.
        sizes = [
            size
            for size in sizes
            if not any(0 < abs(size - other) < SPLIT_DISTANCE for other in sizes)
        ]
        if sizes:
            offsets.append(float(np.median([bin_offset(s, marker) for s in sizes])))
    return offsets


def find_peaks(trace: Trace, config: GlobalConfig) -> DetectedPeaks:
    if config.ploidy > 2:
        raise NotImplementedError("Only diploid mode is implemented.")
    return detect_peaks(trace.measured_sizes, trace.channels, config)


def learn_ladders(
    markers: list[MarkerConfig],
    samples: list[dict[str, list[Peak]]],
    config: GlobalConfig,
    pools: list[str],
) -> list[MarkerConfig]:
    """Copies of the markers, with bins fitted to the peaks of all samples."""
    learned = []
    for marker in markers:
        own = [
            own_peaks(peaks, marker, markers_in(markers, pool))
            for peaks, pool in zip(samples, pools)
            if marker.pool in ("", pool)
        ]
        # Only a split peak shows which of its halves has the full length.
        halves = [full_length(p, marker, config) for p in own if marker.reads_longer]
        sizes = [size for size in halves if size is not None] or [
            size for peaks in own for size in sizes_for_ladder(peaks, marker)
        ]
        learned.append(
            marker.model_copy(update={"ladder": learn_ladder(sizes, marker)})
        )
    return learned


def learn_stutters(
    traces: list[Trace],
    found: list[DetectedPeaks],
    shifts: list[float],
    markers: list[MarkerConfig],
    pools: list[str],
) -> list[MarkerConfig]:
    """Copies of the markers, with how much each one usually stutters."""
    peaks = [f.moved(shift).peaks for f, shift in zip(found, shifts)]
    learned = []
    for marker in markers:
        shares = [
            measure(
                own_peaks(own, marker, markers_in(markers, pool)),
                trace,
                marker,
            )
            for trace, own, pool in zip(traces, peaks, pools)
            if marker.pool in ("", pool)
        ]
        learned.append(
            marker.model_copy(update={"stutter": learn_stutter(shares, marker)})
        )
    return learned


def call_markers(
    found: DetectedPeaks, config: GlobalConfig, markers: list[MarkerConfig]
) -> dict[str, GenotypeResult]:
    return {
        marker.marker: call_marker(
            own_peaks(found.peaks, marker, markers),
            marker,
            config,
            found.max_liz_intensity,
            found.suppressed.get(marker.channel, []),
            own_peaks(found.small, marker, markers),
        )
        for marker in markers
    }


def own_peaks(
    peaks: dict[str, list[Peak]], marker: MarkerConfig, markers: list[MarkerConfig]
) -> list[Peak]:
    """Peaks of the marker's dye, without those in a neighboring marker's range."""

    def within(peak: Peak, other: MarkerConfig) -> bool:
        return other.bins[0] <= peak.position <= other.bins[1]

    neighbors = [m for m in markers if m.channel == marker.channel and m is not marker]
    return [
        peak
        for peak in peaks.get(marker.channel, [])
        if within(peak, marker) or not any(within(peak, m) for m in neighbors)
    ]


def store_peaks(sample: Sample, result: DetectedPeaks) -> None:
    sample.peaks = result.peaks
    sample.suppressed_peaks = result.suppressed
    sample.metadata["max_liz_intensity"] = result.max_liz_intensity


def new_sample(sample_id: str, trace: Trace, config: GlobalConfig) -> Sample:
    """Start a sample from its trace, with peaks found but nothing called yet."""
    sample = Sample(sample_id, f"{sample_id}.fsa", trace=trace)
    store_peaks(sample, find_peaks(trace, config))
    sample.metadata["Sample Name"] = sample_id.split("_")[0]
    return sample


def process_samples(
    samples: list[Sample], config: GlobalConfig, markers: list[MarkerConfig]
) -> list[MarkerConfig]:
    """Call every sample, keeping manual reviews. Returns the markers with bins."""
    traces = []
    for sample in samples:
        # Reuse raw traces, but apply the current detection settings on every run.
        if sample.trace is None:
            sample.trace = load_fsa(sample.file_path)
        traces.append(sample.trace)
    markers, called = call_traces(
        traces, config, markers, [sample.pool for sample in samples]
    )
    check_known(samples, [genotypes for _, genotypes in called])
    check_far_alleles(samples, [genotypes for _, genotypes in called], markers)
    for sample, (peaks, genotypes) in zip(samples, called):
        carry_over_reviews(sample.marker_results, genotypes)
        store_peaks(sample, peaks)
        sample.marker_results = genotypes
    return markers


def check_far_alleles(
    samples: list[Sample],
    called: list[dict[str, GenotypeResult]],
    markers: list[MarkerConfig],
) -> None:
    by_id = {sample.sample_id: sample for sample in samples}
    # Blanks, controls and repeats say nothing about what is usual.
    counted = [not role_text(sample_id, by_id) for sample_id in by_id]
    for marker in markers:
        name = marker.marker
        usual = usual_range(
            (
                g[name].alleles
                for g, counts in zip(called, counted)
                if counts and name in g
            ),
            marker.repeat_unit,
        )
        doubt_far_alleles(marker, [g[name] for g in called if name in g], usual)


def call_file(
    file_path: str, config: GlobalConfig, markers: list[MarkerConfig], pool: str = ""
) -> dict[str, Any]:
    """Analyze a file and return JSON-ready results for the command line."""
    if pool:
        markers = markers_in(markers, pool)
    markers = [m.model_copy(update={"pool": ""}) for m in markers]
    trace = load_fsa(file_path)
    _, [(found, genotypes)] = call_traces([trace], config, markers)
    return {
        "fsa_data": {
            "name": trace.name,
            "smap": trace.smap.tolist(),
            "size_shift": trace.size_shift,
        },
        "detected_peaks": {
            channel: [p.to_dict() for p in peaks]
            for channel, peaks in found.peaks.items()
        },
        "marker_results": {
            name: genotype.to_dict() for name, genotype in genotypes.items()
        },
        "max_liz_intensity": found.max_liz_intensity,
        "suppressed_peaks": found.suppressed,
    }

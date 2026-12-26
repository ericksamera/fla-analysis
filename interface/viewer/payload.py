"""What the trace viewer is given to draw."""

from collections import Counter
from typing import Any

import numpy as np
from numpy.typing import NDArray

from fla_pipeline import review
from fla_pipeline.calling.peak_list import unsure_peaks
from fla_pipeline.config import GlobalConfig, MarkerConfig
from fla_pipeline.core.peak_binner import reading_range
from fla_pipeline.core.size_standard import (
    STANDARD_DYE,
    STANDARDS,
    Sizing,
    sizing_in_file,
    standard_peaks,
)
from fla_pipeline.export.tables import markers_at
from fla_pipeline.models.call import genotype_text, short_text
from fla_pipeline.models.genotype import GenotypeResult
from fla_pipeline.models.peak import SPIKE, TOO_NARROW
from fla_pipeline.models.sample import Sample, sample_labels
from fla_pipeline.models.trace import Trace
from fla_pipeline.pools import markers_in
from fla_pipeline.project import Project
from interface.colors import DYES

MOST_COMPARED = 3  # samples drawn under the call being checked


def viewer_payload(
    project: Project,
    sample_id: str,
    marker_name: str | None,
    waiting: list[tuple[str, str]],
    threshold: float,
    can_undo: bool = False,
) -> dict[str, Any]:
    sample = project.samples[sample_id]
    marker = next((m for m in project.markers if m.marker == marker_name), None)
    own = markers_in(project.markers, sample.pool)
    return {
        "sample": _sample(project, sample_id),
        "samples": _sample_list(project, marker, waiting),
        "trace": _trace(sample.trace),
        "dyes": [{"name": dye, "color": color} for dye, color in DYES.items()],
        "peaks": [
            {
                "dye": dye,
                "size": peak.position,
                "height": round(peak.intensity),
                "saturated": peak.saturated,
                "marker": markers_at(peak.position, dye, own),
            }
            for dye, peaks in (sample.peaks or {}).items()
            if dye != "LIZ"
            for peak in peaks
        ],
        # Peak sizes of every sample in this pool, to suggest a repeat length.
        "pool": [
            {dye: [p.position for p in found] for dye, found in (s.peaks or {}).items()}
            for s in project.samples.values()
            if s.pool == sample.pool
        ],
        "minHeight": project.config.min_peak_height,
        "ploidy": 1 if project.config.ploidy == 1 else 2,
        "markers": [_marker_row(sample, m, threshold) for m in own],
        "call": _call(project, sample, marker, threshold) if marker else None,
        "others": _others(project, sample_id, marker, threshold) if marker else [],
        "toCheck": len(waiting),
        "canUndo": can_undo,
        "hasGallery": bool(project.called_samples and project.markers),
    }


def _sample(project: Project, sample_id: str) -> dict[str, Any]:
    sample = project.samples[sample_id]
    ids = list(project.samples)
    sizing = sample.trace.sizing if sample.trace else None
    return {
        "id": sample_id,
        "name": sample_labels(project.samples)[sample_id],
        "file": f"{sample_id}.fsa",
        "pool": sample.pool,
        "well": sample.trace.well if sample.trace else "",
        "plate": sample.trace.plate if sample.trace else "",
        "population": sample.population,
        "place": f"{ids.index(sample_id) + 1} of {len(ids)}",
        "sizing": f"{sizing.standard}: {sizing.summary}" if sizing else "",
        "sizingProblem": sizing.problem if sizing else "",
        "sizeShift": sample.trace.size_shift if sample.trace else 0.0,
    }


def standard_payload(
    project: Project, sample_id: str, draft: Sizing | None
) -> dict[str, Any]:
    """The size standard of one sample, with a label on each of its peaks."""
    labels = sample_labels(project.samples)
    trace = project.samples[sample_id].trace
    peaks = peaks_of_standard(trace, project.config)
    sizing = draft or sizing_of(trace, project.config)
    misplaced = sizing.misplaced
    signal = trace.channels.get(STANDARD_DYE, np.zeros(0)) if trace else np.zeros(0)
    return {
        "sample": _sample(project, sample_id),
        "samples": [_sizing_row(i, s, labels[i]) for i, s in project.samples.items()],
        "trace": (
            {
                "sized": False,
                "x": list(range(len(signal))),
                "y": {STANDARD_DYE: _whole(signal)},
            }
            if len(signal)
            else None
        ),
        "dyes": [{"name": dye, "color": color} for dye, color in DYES.items()],
        "peaks": [],
        "pool": [],
        "minHeight": 0,
        "ploidy": 2,
        "markers": [
            {"name": m.marker, "dye": m.channel, "low": m.bins[0], "high": m.bins[1]}
            for m in markers_in(project.markers, project.samples[sample_id].pool)
        ],
        "call": None,
        "others": [],
        "toCheck": 0,
        "canUndo": False,
        "hasGallery": bool(project.called_samples and project.markers),
        "standard": {
            "name": sizing.standard,
            "names": list(dict.fromkeys([*STANDARDS, sizing.standard])),
            "sizes": sizing.sizes,
            "summary": sizing.summary,
            "problem": sizing.problem,
            "changed": draft is not None,
            "peaks": [{"scan": s, "height": round(h)} for s, h in peaks.items()],
            "labels": [
                {
                    "size": size,
                    "scan": sizing.scans.get(size),
                    "error": _finite(sizing.errors.get(size)),
                    "bad": size in misplaced,
                }
                for size in sizing.sizes
            ],
        },
    }


def _finite(value: float | None) -> float | None:
    return round(value, 2) if value is not None and np.isfinite(value) else None


def _sizing_row(sample_id: str, sample: Sample, label: str) -> dict[str, Any]:
    sizing = sample.trace.sizing if sample.trace else None
    return {
        "id": sample_id,
        "name": label,
        "note": "Check sizing" if sizing and sizing.problem else "",
        "toCheck": bool(sizing and sizing.problem),
        "sizing": (sizing.problem or sizing.summary) if sizing else "Not checked yet",
    }


def peaks_of_standard(trace: Trace | None, config: GlobalConfig) -> dict[int, float]:
    if trace is None:
        return {}
    return standard_peaks(trace.channels, config.instrument_saturation_value)


def sizing_of(trace: Trace | None, config: GlobalConfig) -> Sizing:
    """The labels behind a trace's sizes, also if it was saved without them."""
    if trace and trace.sizing:
        return trace.sizing
    measured = trace.measured_sizes if trace else np.zeros(0)
    return sizing_in_file(peaks_of_standard(trace, config), measured, None)


def _sample_list(
    project: Project, marker: MarkerConfig | None, waiting: list[tuple[str, str]]
) -> list[dict[str, Any]]:
    """The sample dropdown. Each note says what there is to see in that sample."""
    counts = Counter(s for s, name in waiting if not marker or name == marker.marker)
    labels = sample_labels(project.samples)
    rows = []
    for sample_id, sample in project.samples.items():
        result = (sample.marker_results or {}).get(marker.marker) if marker else None
        found = (sample.peaks or {}).items()
        peaks = sum(len(p) for dye, p in found if dye != "LIZ")
        if result:
            note = short_text(result)
        elif marker and marker.pool not in ("", sample.pool):
            note = "other pool"
        elif counts[sample_id]:
            note = f"{counts[sample_id]} to check"
        else:
            note = f"{peaks} peak{'' if peaks == 1 else 's'}"
        rows.append(
            {
                "id": sample_id,
                "name": labels[sample_id],
                "note": note,
                "toCheck": bool(counts[sample_id]),
            }
        )
    return rows


def usable_scans(trace: Trace) -> NDArray[np.bool_]:
    """Scans with a real size, in ascending order. Ends of a run often have none."""
    size = np.nan_to_num(trace.smap, nan=-1.0, posinf=-1.0, neginf=-1.0)
    before = np.maximum.accumulate(np.concatenate(([0.0], size[:-1])))
    return size > before


def _trace(trace: Trace | None) -> dict[str, Any] | None:
    if trace is None or not any(len(c) for c in trace.channels.values()):
        return None
    if not trace.is_sized:
        length = max((len(c) for c in trace.channels.values()), default=0)
        return {
            "sized": False,
            "x": list(range(length)),
            "y": {dye: _whole(c) for dye, c in trace.channels.items() if len(c)},
        }
    keep = usable_scans(trace)
    return {
        "sized": True,
        "x": np.round(trace.smap[keep], 2).tolist(),
        "y": {
            dye: _whole(channel[keep])
            for dye, channel in trace.channels.items()
            if len(channel) == len(keep)
        },
    }


def _whole(values: NDArray[np.float64]) -> list[int]:
    return np.nan_to_num(values).round().astype(int).tolist()


def _marker_row(
    sample: Sample, marker: MarkerConfig, threshold: float
) -> dict[str, Any]:
    result = (sample.marker_results or {}).get(marker.marker)
    return {
        "name": marker.marker,
        "dye": marker.channel,
        "low": marker.bins[0],
        "high": marker.bins[1],
        "genotype": short_text(result) if result else "",
        "status": review.call_status(result, threshold) if result else "",
        "toCheck": result is not None and review.needs_review(result, threshold),
    }


def reasons_of(result: GenotypeResult) -> list[str]:
    """What is behind a call, the most important first."""
    reasons = list(result.qc_flags)
    if review.automatic_call_changed(result):
        now = genotype_text(review.automatic_alleles(result))
        reasons.insert(0, f"The automatic call has changed since the review, to {now}.")
    return reasons


def _call(
    project: Project, sample: Sample, marker: MarkerConfig, threshold: float
) -> dict[str, Any] | None:
    result = (sample.marker_results or {}).get(marker.marker)
    if result is None:
        return None
    config = GlobalConfig(**marker.merged_with_global(project.config))
    low, high = reading_range(marker, config)
    ladder = marker.active_ladder
    unsure = unsure_peaks(result)
    too_many, total = project.too_many_peaks(marker)
    return {
        "marker": marker.marker,
        "isList": marker.lists_peaks,
        # Samples with too many peaks, if a peak list would suit this marker better.
        "offer": (
            {"count": too_many, "of": total}
            if project.should_list_peaks(marker)
            else None
        ),
        "dye": marker.channel,
        "low": marker.bins[0],
        "high": marker.bins[1],
        "from": low,
        "to": high,
        "bins": (
            [{"name": n, "x": x} for n, x in ladder.bins_between(low, high).items()]
            if ladder
            else []
        ),
        "alleles": result.alleles,
        "status": review.call_status(result, threshold),
        "toCheck": review.needs_review(result, threshold),
        "reviewed": bool(result.review),
        "reasons": reasons_of(result),
        "automatic": genotype_text(review.automatic_alleles(result)),
        "confidence": round(review.automatic_confidence(result), 2),
        "history": result.review_history,
        "candidates": [
            {
                "allele": name,
                "size": peak.position,
                "height": round(peak.intensity),
                "ignored": peak.ignored
                or ("small beside the tallest peak" if name in unsure else ""),
                "isSpike": peak.ignored in (SPIKE, TOO_NARROW),
            }
            for name, peak in review.candidate_peaks(
                sample, marker, project.config
            ).items()
        ],
    }


def _others(
    project: Project, sample_id: str, marker: MarkerConfig, threshold: float
) -> list[dict[str, Any]]:
    """Clear samples to compare with, those that share alleles with this one first."""
    sample = project.samples[sample_id]
    here = set(review.candidate_peaks(sample, marker, project.config))
    clear = [
        call
        for call in project.calls()
        if call.marker == marker.marker
        and call.sample_id != sample_id
        and call.alleles
        and not review.needs_review(call.result, threshold)
        and project.samples[call.sample_id].trace is not None
    ]
    clear.sort(key=lambda call: len(set(call.alleles) & here), reverse=True)

    # Prefer samples that show different alleles over copies of one genotype.
    chosen, seen = [], set()
    for call in clear:
        if tuple(call.alleles) not in seen:
            seen.add(tuple(call.alleles))
            chosen.append(call)
    chosen += [call for call in clear if call not in chosen]

    config = GlobalConfig(**marker.merged_with_global(project.config))
    low, high = reading_range(marker, config)
    others = []
    for call in chosen[:MOST_COMPARED]:
        trace = project.samples[call.sample_id].trace
        if trace is None or len(trace.channels.get(marker.channel, [])) != len(
            trace.smap
        ):
            continue
        window = usable_scans(trace) & (trace.smap >= low) & (trace.smap <= high)
        others.append(
            {
                "id": call.sample_id,
                "name": call.sample_name,
                "genotype": short_text(call.result),
                # Detected peaks only, so that a spike does not set the scale.
                "top": max(
                    (
                        peak.intensity
                        for peak in (project.samples[call.sample_id].peaks or {}).get(
                            marker.channel, []
                        )
                        if low <= peak.position <= high
                    ),
                    default=0.0,
                ),
                "x": np.round(trace.smap[window], 2).tolist(),
                "y": _whole(trace.channels[marker.channel][window]),
            }
        )
    return others

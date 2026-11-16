# fla_pipeline/core/peak_detector.py

from collections import defaultdict
from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.models.peak import Peak
from fla_pipeline.utils.saturation import correct_if_saturated
from typing import Dict, List, Tuple
import numpy as np
from numpy.typing import NDArray
from scipy.signal import find_peaks


def detect_peaks(
    smap: NDArray[np.float64],
    channels: Dict[str, NDArray[np.float64]],
    config: GlobalConfig,
) -> Tuple[Dict[str, List[Peak]], float, Dict[str, List[Tuple[float, float]]]]:
    peak_dict: Dict[str, List[Peak]] = {}
    suppressed_peaks: Dict[str, List[Tuple[float, float]]] = defaultdict(list)

    if len(smap) == 0:
        return peak_dict, 0.0, suppressed_peaks

    # Step 1: Detect peaks per channel
    for ch_name, intensity_array in channels.items():
        if ch_name == "LIZ":
            peak_indices, _ = find_peaks(intensity_array, height=100, distance=3)
        else:
            peak_indices, _ = find_peaks(
                intensity_array, height=config.min_peak_height, distance=3
            )

        peaks: List[Peak] = []
        for peak_index in peak_indices:
            idx = int(peak_index)
            if idx >= len(smap):
                continue

            size = float(smap[idx])
            if size < config.min_peak_position:
                continue

            raw_intensity = float(intensity_array[idx])
            saturated = raw_intensity >= config.instrument_saturation_value

            if saturated:
                corrected_intensity, corrected_position, width = correct_if_saturated(
                    idx, smap, intensity_array
                )
                note = f"Saturated; corrected via Gaussian fit (μ={corrected_position:.2f}, FWHM={width:.2f})"
            else:
                corrected_intensity = raw_intensity
                corrected_position = size
                width = 0.0
                note = ""

            peak = Peak(
                position=round(corrected_position, 2),
                intensity=round(corrected_intensity, 2),
                saturated=saturated,
                note=note,
                corrected_intensity=round(corrected_intensity, 2),
                width=width,
            )

            peaks.append(peak)

        peak_dict[ch_name] = peaks

    # Step 2: Cross-channel artifact detection
    all_peaks: List[Tuple[float, float, str, Peak]] = []
    for channel, peaks in peak_dict.items():
        for pk in peaks:
            all_peaks.append((pk.position, pk.intensity, channel, pk))

    # Group by rounded position
    position_map: Dict[float, List[Tuple[str, float, Peak]]] = defaultdict(list)
    for pos, intensity, ch, pk in all_peaks:
        key = round(pos, 1)  # or 0.2 for tighter tolerance
        position_map[key].append((ch, intensity, pk))

    for peak_group in position_map.values():
        if len(peak_group) < 2:
            continue

        non_liz_peaks = [item for item in peak_group if item[0] != "LIZ"]

        if non_liz_peaks:
            dominant_ch, dom_intensity, dom_pk = max(
                non_liz_peaks, key=lambda item: item[1]
            )

            # Only proceed if dominant peak is saturated or very wide (flat)
            if not dom_pk.saturated and dom_pk.width < 0.2:
                continue
        else:
            continue  # skip suppression entirely if only L

        shared_rounded = round(dom_pk.position, 1)

        for ch, intensity, pk in peak_group:
            # Group order follows channel insertion order, not peak intensity.
            # Pull-up artifacts can only occur in a different channel.
            if ch == dominant_ch:
                continue
            if round(pk.position, 1) != shared_rounded:
                continue

            ratio = intensity / dom_intensity if dom_intensity else 0
            if ratio >= 0.1:
                pk.note += (
                    f" Suppressed: pull-up from {dominant_ch}, ratio={ratio:.2f}."
                )
                suppressed_peaks[ch].append((pk.position, intensity))

                peak_dict[ch] = [p for p in peak_dict[ch] if p is not pk]

    liz_peaks = peak_dict.get("LIZ", [])
    max_liz_intensity = max((p.intensity for p in liz_peaks), default=0.0)
    return peak_dict, max_liz_intensity, suppressed_peaks

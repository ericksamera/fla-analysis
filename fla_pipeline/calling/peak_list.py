"""List the peaks a sample has, without deciding how many copies there are of each."""

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.core.peak_binner import ON_BIN, name_peaks
from fla_pipeline.models.genotype import PEAK_LIST, GenotypeResult
from fla_pipeline.models.peak import Peak

SMALLEST_SHARE = 0.1  # of the sample's tallest peak in the range


def call_peak_list(
    peaks: list[Peak], marker: MarkerConfig, config: GlobalConfig
) -> GenotypeResult:
    """Present: tall enough by itself and beside the tallest peak. Unsure: only one.

    `peaks` includes those under the minimum height. The unsure ones are kept apart,
    because scoring them as absent would make samples look more different than they are.
    """
    low, high = marker.bins
    inside = [p for p in peaks if low - ON_BIN <= p.position <= high + ON_BIN]
    named = name_peaks(inside, marker, config)
    tallest = max((p.intensity for p in named.values()), default=0.0)
    present, unsure = [], []
    for name, peak in sorted(named.items()):
        passed = [
            peak.intensity >= config.min_peak_height,
            peak.intensity >= SMALLEST_SHARE * tallest,
        ]
        if all(passed):
            present.append(name)
        elif any(passed):
            unsure.append(name)

    if not present:
        reason = f"No peaks above the minimum height in range for {marker.marker}."
        return GenotypeResult.no_call(marker.marker, PEAK_LIST, reason)
    result = GenotypeResult(
        marker=marker.marker,
        alleles=present,
        confidence=0.95,
        strategy=PEAK_LIST,
        qc_flags=[f"{len(present)} peaks listed; copies of each are not known."],
        metadata={"unsure": unsure},
    )
    if unsure:
        result.qc_flags.append(f"Too small to be sure: {', '.join(map(str, unsure))}.")
    for name in present:
        # A saturated peak is certainly there, whatever its true height.
        if named[name].doubt and not named[name].saturated:
            result.add_doubt(f"The {name} bp peak {named[name].doubt}.")
    if marker.most_alleles and len(present) > marker.most_alleles:
        result.add_doubt(
            f"{len(present)} peaks, but this marker can have at most "
            f"{marker.most_alleles}."
        )
    return result


def unsure_peaks(result: GenotypeResult) -> list[int]:
    """Peaks that are neither present nor absent. A person's review settles them."""
    if result.review:
        return []
    return list(result.metadata.get("unsure", []))

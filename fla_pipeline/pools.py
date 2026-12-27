"""Marker pools: one sample run in several files, each with other markers.

Pools only matter while peaks are read. A file is checked for the markers that were in
its tube, and the files of one sample are joined before anything is worked out.
"""

import re
from collections import Counter, defaultdict
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from fla_pipeline.config.marker_config import MarkerConfig
from fla_pipeline.models.sample import SAMPLE, UNKNOWN, Sample

# A letter or number has to end there, so that "Pool_B1" is not read as pool B.
POOL_NAME = re.compile(
    r"(?<![a-z0-9])(pool|panel|multiplex|plex|mix)[\s_-]*(\d+[a-z]?|[a-z])(?![a-z0-9])",
    re.IGNORECASE,
)
SEPARATORS = " _-."

# A marker belongs to a pool if this share of its files have peaks, and few others do.
MOST_HAVE_PEAKS = 0.5
FEW_HAVE_PEAKS = 0.1


def markers_in(markers: Sequence[MarkerConfig], pool: str) -> list[MarkerConfig]:
    """The markers to look for in a file of this pool."""
    return [m for m in markers if m.pool in ("", pool)]


# --- What file names say ---


def pool_in_name(sample_id: str) -> str:
    found = POOL_NAME.search(sample_id)
    return f"{found[1].capitalize()}{found[2].upper()}" if found else ""


def name_without_pool(sample: Sample) -> str:
    """The sample's own name, which its files from other pools have too."""
    name = POOL_NAME.sub("", sample.name).strip(SEPARATORS)
    if name:
        return name
    rest = POOL_NAME.sub("_", sample.sample_id).strip(SEPARATORS)
    return rest.split("_")[0].strip(SEPARATORS) or sample.name


def suggest_pools(
    samples: Mapping[str, Sample], known: Sequence[str]
) -> dict[str, str]:
    """Pools for files that have none yet, unless it would not make a difference."""
    spelled = {pool.casefold(): pool for pool in known}
    found = {
        sample_id: spelled.get(pool.casefold(), pool)
        for sample_id, sample in samples.items()
        if not sample.pool and (pool := pool_in_name(sample_id))
    }
    return found if known or len(set(found.values())) > 1 else {}


# --- One sample from several files ---


@dataclass
class Joined:
    first: dict[str, str] = field(default_factory=dict)  # each file's first file
    # Pools a sample has no file for, by its first file.
    missing: dict[str, list[str]] = field(default_factory=dict)
    # Names that can't be joined, because a pool has several files with that name.
    unclear: list[str] = field(default_factory=list)
    populations: dict[str, str] = field(default_factory=dict)  # by first file
    differing: list[str] = field(default_factory=list)  # names with two populations


def join_files(samples: Mapping[str, Sample], left_out: set[str]) -> Joined:
    """Files with the same sample name in different pools are one sample.

    `left_out` are repeats, controls and blanks, which stay by themselves.
    """
    joined = Joined()
    groups: dict[str, list[str]] = defaultdict(list)
    for sample_id, sample in samples.items():
        joined.first[sample_id] = sample_id
        if sample.pool and sample_id not in left_out:
            groups[sample.name.casefold()].append(sample_id)
    pools = sorted({samples[i].pool for group in groups.values() for i in group})
    for group in groups.values():
        found = Counter(samples[sample_id].pool for sample_id in group)
        if found.most_common(1)[0][1] > 1:
            joined.unclear.append(samples[group[0]].name)
            continue
        joined.first.update(dict.fromkeys(group, group[0]))
        absent = [pool for pool in pools if pool not in found]
        if absent:
            joined.missing[group[0]] = absent
    _settle_populations(joined, samples)
    return joined


def _settle_populations(joined: Joined, samples: Mapping[str, Sample]) -> None:
    """One population for each sample, also if only one of its files has it."""
    found: dict[str, dict[str, None]] = defaultdict(dict)
    for sample_id, first in joined.first.items():
        found[first][samples[sample_id].population] = None
    for first, populations in found.items():
        named = [name for name in populations if name != UNKNOWN]
        joined.populations[first] = named[0] if named else UNKNOWN
        if len(named) > 1:
            joined.differing.append(samples[first].name)


def pools_from_peaks(
    markers: Sequence[MarkerConfig],
    samples: Mapping[str, Sample],
    has_peaks: set[tuple[str, str]],
) -> dict[str, str]:
    """A pool for each marker without one, if only one pool's files show its peaks.

    `has_peaks` holds (sample_id, marker name).
    """
    files: dict[str, list[str]] = defaultdict(list)
    for sample_id, sample in samples.items():
        if sample.pool and sample.kind == SAMPLE:
            files[sample.pool].append(sample_id)
    if len(files) < 2:
        return {}
    found = {}
    for marker in markers:
        if marker.pool:
            continue
        shares = {
            pool: sum((i, marker.marker) in has_peaks for i in ids) / len(ids)
            for pool, ids in files.items()
        }
        best = max(shares, key=lambda pool: shares[pool])
        others = [share for pool, share in shares.items() if pool != best]
        if shares[best] >= MOST_HAVE_PEAKS and max(others) <= FEW_HAVE_PEAKS:
            found[marker.marker] = best
    return found

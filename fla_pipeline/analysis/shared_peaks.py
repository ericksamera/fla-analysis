"""Compare samples by the peaks they share, for markers read as a peak list.

Nothing here needs to know how many copies of a peak there are. Statistics that do, such
as heterozygosity or FST, can't be used on a peak list.
"""

import numpy as np
import pandas as pd

from fla_pipeline.calling.peak_list import unsure_peaks
from fla_pipeline.models.call import Call


def presence_table(calls: list[Call]) -> pd.DataFrame:
    """1 for present, 0 for absent and empty for unsure.

    One row for each sample and one column for each (marker, peak). A sample without any
    peaks failed, so its peaks are unsure rather than absent.
    """
    columns = sorted({(c.marker, allele) for c in calls for allele in c.alleles})
    samples = list(dict.fromkeys(c.sample_id for c in calls))
    table = pd.DataFrame(
        np.nan, index=samples, columns=pd.Index(columns, tupleize_cols=False)
    )
    for call in calls:
        if not call.alleles:
            continue
        unsure = unsure_peaks(call.result)
        for marker, allele in columns:
            if marker == call.marker and allele not in unsure:
                present = allele in call.alleles
                table.at[call.sample_id, (marker, allele)] = float(present)
    return table


def shared_peaks(table: pd.DataFrame) -> pd.DataFrame:
    """Peaks two samples share, of all peaks that either has (Jaccard similarity).

    Peaks that are unsure in one of the two are left out. Empty if none are left.
    """
    values = table.to_numpy()
    known = ~np.isnan(values)
    present = np.nan_to_num(values) > 0
    both = present.astype(int) @ present.T.astype(int)
    # Present in the row's sample, and known in the column's.
    comparable = (present & known).astype(int) @ known.T.astype(int)
    either = comparable + comparable.T - both
    shares = np.divide(both, either, out=np.full(both.shape, np.nan), where=either > 0)
    return pd.DataFrame(shares, index=table.index, columns=table.index)


def most_alike(shares: pd.DataFrame, count: int = 8) -> list[tuple[str, str, float]]:
    """The pairs of samples that share the largest part of their peaks."""
    values = shares.to_numpy(dtype=float)
    samples = [str(name) for name in shares.index]
    pairs = [
        (samples[first], samples[second], float(values[first, second]))
        for first, second in zip(*np.triu_indices(len(samples), 1))
        if not np.isnan(values[first, second])
    ]
    return sorted(pairs, key=lambda pair: -pair[2])[:count]

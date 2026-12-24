from typing import BinaryIO

import numpy as np
from Bio import SeqIO

from fla_pipeline.models.trace import Trace

# Where the instrument software stores each processed dye.
CHANNEL_TAGS = {
    "6-FAM": "DATA9",
    "VIC": "DATA10",
    "NED": "DATA11",
    "PET": "DATA12",
    "LIZ": "DATA205",  # Size standard
}
SIZE_TAG = "SMap2"


def load_fsa(source: str | BinaryIO) -> Trace:
    """Read a .fsa or .ab1 file, given its path or an open binary file."""
    record = SeqIO.read(source, "abi")
    raw = record.annotations["abif_raw"]
    return Trace(
        name=record.name,
        smap=np.array(raw.get(SIZE_TAG, []), dtype=float),
        channels={
            dye: np.array(raw.get(tag, []), dtype=float)
            for dye, tag in CHANNEL_TAGS.items()
        },
    )

from typing import BinaryIO

import numpy as np
from Bio import SeqIO

from fla_pipeline.config.global_config import GlobalConfig
from fla_pipeline.core.size_standard import size_trace, standard_named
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
STANDARD_TAG = "StdF1"


def load_fsa(source: str | BinaryIO) -> Trace:
    """Read a .fsa or .ab1 file, given its path or an open binary file.

    The trace is sized from its size standard if the file has no usable sizes.
    """
    record = SeqIO.read(source, "abi")
    raw = record.annotations["abif_raw"]
    channels = {
        dye: np.array(raw.get(tag, []), dtype=float)
        for dye, tag in CHANNEL_TAGS.items()
    }
    standard = raw.get(STANDARD_TAG, b"")
    smap, sizing = size_trace(
        np.array(raw.get(SIZE_TAG, []), dtype=float),
        channels,
        standard_named(standard.decode(errors="replace") if standard else ""),
        GlobalConfig().instrument_saturation_value,
    )
    return Trace(name=record.name, smap=smap, channels=channels, sizing=sizing)

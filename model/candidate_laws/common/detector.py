"""The signed chart tables of the booked detector, read from a stored file with a fixed digest."""

import gzip
from functools import cache
from hashlib import sha256
from pathlib import Path

import numpy as np

TABLES = Path(__file__).resolve().parent / "tables"
# SHA-256 of the decompressed tables.
TABLES_SHA256 = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"


@cache
def table():
    """Read the shared signed chart, pulse probabilities and held pair correlations."""
    data = gzip.decompress((TABLES / "tables.bin.gz").read_bytes())
    if sha256(data).hexdigest() != TABLES_SHA256:
        raise ValueError("Detector charts do not match the table contract")
    layout = np.dtype(
        [
            ("magic", "S8"),
            ("frame", "u1", (12,) * 4),
            ("product", "u1", (60, 60)),
            ("inverse", "u1", 60),
            ("length", "u1", 120),
            ("permutation", "u1", (120, 12)),
            ("code", "<f8", (120, 157, 24, 2)),
            ("pair", "<f8", (120, 157, 3, 3, 2)),
        ]
    )
    return np.frombuffer(data, dtype=layout)[0]

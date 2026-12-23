"""Read the integer receipts of a run."""

import json
from pathlib import Path

import numpy as np


def read_words(folder, rounds=None):
    """Receipts as Python integers: result[round][observer][side number]."""
    folder = Path(folder)
    layout = json.loads((folder / "words.json").read_text())
    count = layout["integers_per_round"]
    rounds = range(layout["rounds"] + 1) if rounds is None else rounds
    out = {}
    with open(folder / "words.bin", "rb") as f:
        for t in rounds:
            width = layout["bytes_per_integer"][t]
            f.seek(layout["offset_of_round"][t])
            block = f.read(width * count)
            values = [int.from_bytes(block[i : i + width], "little", signed=True) for i in range(0, len(block), width)]
            out[t] = np.array(values, dtype=object).reshape(-1, 3)
    return out

"""Make the four probabilities for the Atlas release slider from the checked archive."""

import argparse
import json
from pathlib import Path

import numpy as np

from .depth import digest
from .pack import HERE


def render(archive, destination):
    expected = json.loads((HERE / "receipts/release.json").read_bytes())["files"]
    if digest(archive) != expected["long_13952.npz"]:
        raise ValueError("Release archive mismatch")
    with np.load(archive, allow_pickle=False) as data:
        rows = data["panel_00"][:, [2, 4, 5, 7]]
        if rows.shape != (13953, 4) or not np.all(
            (rows >= -1e-10) & (rows <= 1 + 1e-10)
        ):
            raise ValueError("Invalid detector probabilities")
        counts = np.rint(rows * 1000000).astype(int)
    destination.write_text(json.dumps(counts.tolist(), separators=(",", ":")) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("destination", type=Path)
    a = p.parse_args()
    render(a.archive, a.destination)

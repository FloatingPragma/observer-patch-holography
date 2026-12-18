"""Four stored complete small spheres: wiring, ballots, home loads and the first electric reading."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
SEED = 2026120113
# The data release, the seed and the SHA-256 of every stored archive, manifest and preparation journal.
PINS = json.loads((HERE / "preparations.json").read_bytes())


def preparation(level):
    """Read the stored wiring, ballots, home loads and first electric reading of a complete sphere."""
    pin = PINS["levels"][str(level)]
    file = RUNS / f"level{level}-seed{SEED}.npz"
    if PINS["seed"] != SEED or sha256(file.read_bytes()).hexdigest() != pin["archive"]:
        raise ValueError("Preparation does not match the stored archive")
    with np.load(file, allow_pickle=False) as z:
        return {
            k: z[k]
            for k in ["neighbors", "reverse", "mouths", "primary_rows", "electric"]
        }

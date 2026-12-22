"""Read the gauge-invariant cyclic sign of the real same-sector orbit independently."""

import argparse
import gzip
from hashlib import sha256
from pathlib import Path

import numpy as np

from .__main__ import SHOTS, encoded
from .instrument import WAIT, extract

HERE = Path(__file__).resolve().parent
SEEDS = (267919, 267923)
STRIDE = 8


def acquire():
    source_hash, _, sources = extract()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        readings = {}
        for p, (_, _, u1, u0, u, h) in sources.items():
            for label, mat, vec in (("occupied", u1, u), ("blank", u0, h)):
                step = np.linalg.matrix_power(mat, STRIDE)
                # Every successive short rotation has angle below pi/2,
                # sufficient for positive real overlap for every possible input.
                if (np.trace(step) - 1) / 2 <= 0:
                    raise ArithmeticError("need finer orbital sampling")
                for k in WAIT:
                    rays = [
                        np.linalg.matrix_power(mat, j) @ vec
                        for j in range(0, k + 1, STRIDE)
                    ]
                    rho = np.eye(3)
                    for ray in rays:
                        rho = rho @ np.outer(ray, ray.conj())
                    z = np.trace(rho)
                    counts = [
                        rng.binomial(SHOTS, (1 + np.clip(t, -1, 1)) / 2)
                        for t in (z.real, z.imag)
                    ]
                    readings[f"{p}/{label}/{k}"] = [
                        [int(yes), int(SHOTS - yes)] for yes in counts
                    ]
        labs.append({"seed": seed, "panels": readings})
    return {
        "schema": "mv.rest.orbital-cyclic.v1",
        "sphere_excerpt": source_hash,
        "shot_count": SHOTS,
        "stride": STRIDE,
        "labs": labs,
        "original_starts": 2 * 2 * len(sources) * len(WAIT) * 2 * SHOTS,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    record = encoded(acquire())
    path = HERE / "orbit.json.gz"
    if opt.write:
        with path.open("xb") as f:
            f.write(gzip.compress(record, mtime=0))
    elif gzip.decompress(path.read_bytes()) != record:
        raise ValueError("cyclic measurement bank changed")
    print("Cyclic orbital ledger", sha256(record).hexdigest())

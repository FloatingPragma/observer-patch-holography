"""Predict ordinary sightings from every-exit signs without consulting a ruler.

At cut t after t-1 layers the probabilities are multiples of 2^(1-t).
Keep the raw signs as well so rank can also be checked without rounding.
"""

import json

import numpy as np

from . import free_reading as f
from .registration import HERE, digest

POOL = HERE / "free_pool.json"
PLAN = HERE / "free_predictions.json"
SCALE = 2**15


def infer(rec):
    g, currents, w = f.currents(rec)
    assert g == 1
    assert len(currents) * f.EPS < 1 / (2 * SCALE)
    p = np.eye(9)[f.r.NAMES.index("B")]
    grid = [p.copy()]
    for (t, edge, *_), j in zip(rec["visits"], currents, strict=True):
        i, k = f.joint.index(edge)
        p[i] -= j
        p[k] += j
        if t == len(grid):
            grid.append(p.copy())
        else:
            assert t == len(grid) - 1
            grid[-1] = p.copy()
    grid = np.array(grid)
    assert np.array_equal(grid[np.array(f.CUTS) - 1], w)
    predicted = np.rint(grid * SCALE).astype(int)
    for i, row in enumerate(predicted):
        assert (row % (2 ** (15 - i)) == 0).all()
        assert row.min() >= 0 and row.sum() == SCALE
    assert abs(grid - predicted / SCALE).max() < 24 * f.EPS
    return grid, predicted


def make():
    data = json.loads(POOL.read_bytes())
    previous = json.loads(f.RAW.read_bytes())
    for k in (
        "manifest_sha256",
        "registration_sha256",
        "launch",
        "holders",
        "attempts",
        "cuts",
    ):
        assert data[k] == previous[k]
    assert data["attempts"] == f.N and data["cuts"] == f.CUTS
    a, b = (data["receivers"][l] for l in "CD")
    assert (a["stop"], b["stop"]) == (16, 17)
    _, p = infer(a)
    _, q = infer(b)
    assert np.array_equal(p, q)
    return {
        "manifest_sha256": data["manifest_sha256"],
        "pool_sha256": digest(POOL),
        "sites": f.r.NAMES,
        "denominator": SCALE,
        "sighting_numerators": p.tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

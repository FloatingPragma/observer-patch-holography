"""Cross-check packed three-upper simulation against the registered finite sector."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import invariant, release, trio


def test_small_raw_path():
    priority = [3, 1, 4, 2, 5, 6]
    order = sorted(range(6), key=priority.__getitem__)
    sector = Sector(
        [(j, j + 1) for j in order], {j: 4 * int(j < 3) for j in range(7)}, [0] * 6
    )
    loc = np.array([np.flatnonzero(w) for w in sector.words])
    x, y, z = loc.T
    a = np.arange(len(x)) + 1
    b = a**2 % 7
    src = [(*q, r, s) for q, r, s in zip(loc, a, b, strict=True)]
    v = a + 1j * b
    v /= np.linalg.norm(v)
    for layer in reversed(invariant.align(priority)[0]):
        v = expm(1j * sector._generator([order.index(j) for j in layer])) @ v
    for r in release.launch(priority, src, 9):
        if r[0] >= 0:
            out = sector.evolve(int(r[0]) * len(sector.layers), v)
        elif r[0] == -18:
            out = v
            for _ in range(9):
                for layer in sector.layers:
                    matrix = sector._generator(layer)
                    contact = [
                        sum(w[order[i]] == w[order[i] + 1] == 4 for i in layer)
                        for w in sector.words
                    ]
                    out = expm(-1j * (matrix + np.pi / 2 * np.diag(contact))) @ out
        else:
            out = v
            for _ in range(int(-r[0])):
                for perm in sector.swaps:
                    out = out[perm]
        p = abs(out) ** 2
        np.testing.assert_allclose(
            r[1:],
            [1, p @ loc.mean(axis=1), p @ (z - x + 1), p @ (z - x == 2), 1, 1, 1],
            atol=1e-12,
            rtol=0,
        )


def test_long_receipt():
    data = json.loads(Path(release.__file__).with_suffix(".json").read_bytes())
    assert data["source_sha256"] == trio.read()["source_sha256"]
    assert data["registered"][-1]["count"] == data["whole"][-1]["count"] == 350
    assert data["support"]["first_possible_end"] > 280
    assert data["free"][-1]["count"] == 350
    for name in ("whole", "free"):
        assert data[name][0]["count"] == 280
        assert data[name][0]["gaps_below"]["10"] < 0.4
    for r in data["registered"]:
        assert r["gaps_below"]["64"] > 0.579277 and r["gaps_below"]["104"] > 0.807282

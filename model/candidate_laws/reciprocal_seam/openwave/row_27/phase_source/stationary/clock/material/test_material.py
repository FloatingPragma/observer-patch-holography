"""Verify the symmetry and read the clock intervals independently."""

import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.clock.material.measure import (
    HERE,
    Survey,
    CLOCKS,
    read_angle,
)


def test_arms():
    s = Survey(4)
    g = s.dual
    mirror = {0: 0, 1: 2, 2: 1}
    edges = [(0, 1), (0, 2)]
    while edges:
        a, b = edges.pop()
        c = set(g[a]) & set(g[b])
        if c - mirror.keys():
            (x,) = c - mirror.keys()
            (y,) = (set(g[mirror[a]]) & set(g[mirror[b]])) - {
                mirror[j] for j in c if j in mirror
            }
            mirror[x] = y
            edges.extend([(a, x), (b, x)])
    lookup = {frozenset(v): i for i, v in s.faces.items()}
    perm = {i: lookup[frozenset(mirror[j] for j in f)] for i, f in s.faces.items()}
    assert all(perm[perm[i]] == i for i in perm)
    assert all(perm[b] in s.g[perm[a]] for a, b in s.full.seams)
    assert [perm[x] for x in (512, 768, 256, 1024, 13, 15)] == [
        768,
        512,
        1024,
        256,
        13,
        15,
    ]
    for _, _, *stocks in CLOCKS:
        assert sorted(perm[v] for v in stocks) == sorted(stocks)


def test_angular_readout():
    d = json.loads((HERE / "readings.json").read_text())
    for r in d["clocks"]:
        a, b = read_angle(r["counts"])
        assert a < r["predicted"] < b and b - a < 0.000005
    a, b, c, e = np.array(d["four_magnetic_changes"]).T
    y = (a - b - c + e) / 2e12
    assert max(abs(y)) > 1e-4 and not y[:13].any()

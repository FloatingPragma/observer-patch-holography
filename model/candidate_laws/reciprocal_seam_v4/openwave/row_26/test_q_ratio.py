"""Two receiving faces and the fixed-volume double ratio."""

from fractions import Fraction as F
from math import asin, log

import numpy as np
import sympy as sp

from . import q_release as qr


def test_same_material_stops_both_rims():
    p, h, panel, ids = qr.apparatus()
    g = p.chart
    q = tuple(p.reg["panels"]["Q"]["tap"])
    bk = (h["B"], h["K"])
    # First oriented dart on each marked neighbour, read on an untouched side.
    # Numbers are short holder addresses (add 1597170000).
    designs = [
        [(7412, 7456), (7413, 7415), (7432, 7456), (7413, 7421), (7428, 7431)],
        [
            (7736, 7784),
            (7412, 7456),
            (7781, 7783),
            (7432, 7435),
            (7765, 7773),
            (7765, 7767),
        ],
    ]
    for i, idx in enumerate(ids):
        start = qr.sharp(h, panel, idx, False), [F()] * len(g.area)
        state = qr.fb.step(g, start)
        assert 9 * state[0][q] == [0, 2, -2, 0][i]
        assert 9 * state[0][bk] == [-9, -13, -13, -17][i]
        for tap, design in zip((q, bk), designs, strict=True):
            f = g.index[tap[::-1]]
            results = qr.probes(g, f, state)
            assert [tuple(j - 1597170000 for j in r["send"]) for r in results] == design
            expected = [2, 1, 1, 1, 1] if tap == q else [1] * 6
            assert [9 * r["transfer"] for r in results] == expected
            for row in results:
                pilot = g.index[row["send"]]
                read = row["read"]
                assert g.index[read] == f
                assert all(
                    g.index[d[::-1]] != g.index[read[::-1]] for d in g.boundary[pilot]
                )
    for sign in (-1, 1):
        rates = qr.rates(panel, ids, sign * asin(1 / 3) / 2)
        high = (3 + sign) / 6
        np.testing.assert_allclose(
            rates,
            [(1 - high) / 2, high / 2, high / 2, (1 - high) / 2],
            rtol=0,
            atol=2e-14,
        )


def ratio(q, b):
    def change(pair):
        a, c = pair
        return (a + 2 * c) / (2 * a + c)

    return change(q) / change(b)


def test_clock_cancellation_and_sharp_error_floor():
    # Vary the common squared duration freely by group and static gain by site.
    assert ratio((F(3), F(300)), (F(7), F(700))) == 1
    assert ratio((F(2), F(1)), (F(1), F(2))) == F(16, 25)
    r, x = sp.symbols("r x")
    diff = (1 + 2 * x) * (2 + r * r * x) * (2 * r + 1) ** 2 - (2 + x) * (
        1 + 2 * r * r * x
    ) * (r + 2) ** 2
    assert sp.expand(diff - 6 * (r**2 - 1) * (r * x - 1) ** 2) == 0
    delta = F(18, 10**6)
    floor = ((3 - delta) / (3 + delta)) ** 2
    assert 1 - floor < F(24, 10**6)
    hi, lo = 1 / (1 - delta), 1 / (1 + delta)
    assert ratio((hi, lo), (lo, hi)) == floor
    assert 19254 < log(2) / (2 * delta) < 19255

"""Independent checks of cost bounds, coherent motion and the two switches."""

from fractions import Fraction as F
from itertools import combinations
from math import cos, sin, sqrt

import numpy as np

from .study import G, RATE, matrices, motion, repair, sources


def test_strict_and_alternate_screens():
    eps = np.cross(np.eye(3, dtype=int)[:, None], np.eye(3, dtype=int)[None])
    x = np.einsum("abi,cdj,efk,ijk->abcdef", eps, eps, eps, eps)
    z = np.einsum("abd,cef->abcdef", eps, eps)
    assert np.sum(x * z) ** 2 * 3 == np.sum(x * x) * np.sum(z * z)
    for i, (cuts, q) in enumerate(sources()):
        rows = repair(cuts, q)
        assert [r["electric"] for r in rows.values()] == ["1/4", "1/12"]
        assert [r["replacement"] for r in rows.values()] == ["6/5", "14/15"]
        assert sum(F(r["cut"]) for r in rows.values()) == F(8, 5)
        total = 0
        for e, region in cuts.items():
            ids = [n for n, v in enumerate((1, 2, 4, 5, 7, 8)) if v in region]
            floor = 4 * int(len(ids) % 3 != 0)
            total += floor
            for y in (x, z):
                price = 4 * len(ids) * y + sum(
                    3 * y.swapaxes(a, b) - y for a, b in combinations(ids, 2)
                )
                if i == 1 and e == (4, 5) and y is x:
                    assert np.sum(price * y) == 6 * np.sum(y * y)
                else:
                    np.testing.assert_array_equal(price, floor * y)
        assert total == (28, 24)[i]
        _, _, costs = matrices(cuts)
        spectrum = np.linalg.eigvalsh(3 * sum(costs.values()))
        np.testing.assert_allclose(
            spectrum,
            ([28, 28, 34, 40, 46], [24, 33, 39, 45, 51])[i],
            rtol=0,
            atol=1e-12,
        )


def test_switches():
    for i, (cuts, _) in enumerate(sources()):
        for rate in (0, RATE, G):
            trial = motion(cuts, rate)
            r = float(rate)
            w = sqrt(G**2 + G * r + r**2)
            s = sin(w) / w
            delta = 2 * (r - G)
            net = (
                -6
                * G**2
                * s
                * ((r + G / 2) * s * (cos(delta) - 1) + cos(w) * sin(delta))
            )
            assert abs(net - trial["BA"]["net"]) < 1e-12
            if rate == RATE:
                assert (
                    abs(trial["BC"]["net"] - (3.479536819370579, -0.427536001333307)[i])
                    < 1e-12
                )
            if rate == G and i == 0:
                t = sin(sqrt(3) * G) / sqrt(3)
                h = (cos(sqrt(3) * G) - 1) / 3
                assert abs(6 * G * (t * t + (t - h) ** 2) - trial["BC"]["net"]) < 1e-12

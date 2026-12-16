"""A terminal exchange sign and a sign strictly inside the release are different tests."""

from math import hypot, sin

import numpy as np
import pytest

from . import fair_release as f


@pytest.mark.parametrize("label,e", [(4, 0), (5, 0), (1, 85), (3, -2)])
def test_sign_timing_and_eraser(label, e):
    pair = f.Sector([(0, 16)], {0: 0, 16: label}, [e])
    j = f.CHARGE_THIRDS[label]
    d = j * (2 * e + j) / 216
    g = f.RATE
    w = hypot(g, d)
    swap = np.eye(2)[pair.swaps[0]]
    h = pair.hamiltonian

    def p(n):
        return (g * sin(n * w) / w) ** 2

    def a(n):
        return 2 * d * p(n) / g

    def probability(v):
        return np.vdot(v, v).real

    for n, m in ((1, 1), (2, 2), (3, 5)):
        v = pair.evolve(n)
        proj, eraser = [], []
        for s in (1, -1):
            z = (v + s * swap @ v) / 2
            assert abs(probability(z) - (1 + s * a(n)) / 2) < 1e-13
            assert abs(abs(z[1]) ** 2 - probability(z) / 2) < 1e-13
            post = pair.evolve(m, z / np.linalg.norm(z))
            assert abs(abs(post[1]) ** 2 - (1 - s * a(m)) / 2) < 1e-13
            proj.append(z)
            t = (v + 1j * s * swap @ v) / 2
            assert abs(probability(t) - 0.5) < 1e-13
            assert (
                abs(2 * abs(t[1]) ** 2 - (0.5 + s * g * sin(2 * n * w) / (2 * w)))
                < 1e-13
            )
            eraser.append(t)
        loss = sum(np.vdot(z, h @ z) for z in proj) - np.vdot(v, h @ v)
        assert abs(loss - d * (1 - 2 * p(n))) < 1e-13
        for outputs in (proj, eraser):
            swapped = sum(
                probability(z) * abs(pair.evolve(m, z / np.linalg.norm(z))[1]) ** 2
                for z in outputs
            )
            assert abs(swapped - (1 - a(n) * a(m)) / 2) < 1e-13
            if label == 5 and e == 0 and n == 2:
                assert abs(swapped - 0.49440265184) < 1e-10
                assert abs(loss + 0.04143237967) < 1e-10

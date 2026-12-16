"""Independent exponential replay before any read, full columns plus held comparisons."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import expm

from . import free_ping as f
from ...runner import check

m = f.m


def test_full_native_replay():
    check(f.report(), json.loads(f.OUT.read_bytes()))
    for occupied in (False, True):
        s, x, y = m.guide()
        if not occupied:
            s = m.Sector(
                s.edges, dict.fromkeys(m.E, 1) | {m.E[0]: 5}, [-2] * len(s.edges)
            )
            x = np.array([m.E.index(s.owners[w.index(5)]) for w in s.words])
            y = np.full_like(x, -1)
        turns = [expm(-1j * s._generator(row)) for row in s.layers]
        for d in range(1, 5):
            o = 9 - 2 * d
            v = (x[:, None] == [8, 9]).astype(complex)
            if occupied:
                v[~np.isin(y, [o - 1, o])] = 0
            for h, forms in enumerate(f.hist(d, occupied), 1):
                v = turns[h % 2] @ v
                for sel, r in zip([y == o, x == o, x == 10 - d], forms, strict=True):
                    p = v[sel].conj().T @ v[sel]
                    np.testing.assert_allclose(
                        [
                            p[1, 1].real,
                            p[0, 0].real - p[1, 1].real,
                            p[0, 1].real,
                            -p[0, 1].imag,
                        ],
                        r.astype(float),
                        atol=5e-14,
                        rtol=0,
                    )


def test_earliest_and_held():
    for d in range(1, 5):
        c, b, k, w = f.forms(d)
        i = 2 * d - 2
        j = i + 2
        assert not np.any([u[:j, 2:] for u in (c, b, k)])
        assert not np.any([u[:i, 1:] for u in (c, b, k)])
        assert not np.any(k[i])
        assert b[i].tolist() == [0, F(1, 2 ** (2 * d - 1)), 0, 0]
        assert c[i, 0] > 0 and c[i, 0] + c[i, 1] > 0
        det = f.cross(c[j], b[j])
        assert det * (det + f.cross(c[j], k[j]) / 2) > 0
        assert w[d].tolist() == [0, F(d - 1, 4**d), -F(1, 2 * 4**d), -F(1, 2 * 4**d)]
        for p in (0.5, 0.2, m.edge_rate()):
            for v in ([1, 0.5, 1, 0], [1, 0.5, 0, 1], [1, 0.8, -0.25, -0.5]):
                a, t = ([p * (c[h] @ v), (b[h] + p * k[h]) @ v] for h in (i, j))
                np.testing.assert_allclose(
                    f.inverse(d, a, t), [p, *v[1:]], rtol=0, atol=2e-12
                )
                if d == 2:
                    pred = (256 * t[0] - 8 * a[0] * (34 + 32 * a[1])) / 96
                    assert abs(pred - p * (w[d] @ v)) < 1e-15


def test_colour_only_phase_and_prediction():
    c, _, _, w = f.forms(3)
    assert c[6, 2] - c[6, 3] == F(82, 8192)
    assert w[3, 2] == w[3, 3]
    assert f.cross(c[6], c[7]) == F(-114, 8192**2)
    weights = [-F(120647, 3648), F(5146, 57), -F(128, 19), F(2624, 57)]
    assert (weights @ c[[0, 4, 6, 7]] == w[3]).all()
    assert sum(map(abs, weights)) < 177
    assert m.edge_rate() * 82 / 8192 > 2 * 0.00028

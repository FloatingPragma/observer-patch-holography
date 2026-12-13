"""Enclose the six local lines by residuals and check the measured bridge."""

from itertools import combinations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from scipy.linalg import expm

from ...runner import check
from . import resonant_bridge as r

DATA = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())
iv = MPIntervalContext()
iv.dps = 36


def local_sweep(words, d, v):
    # In hub, inner, outer order, enumerate the two-word blocks explicitly.
    g = iv.pi / 4
    e = [iv.mpf((9, 0, 18)[w.index(5)]) / 108 for w in words]
    for leaf in (2, 1):
        out = []
        for i, w in enumerate(words):
            z = list(w)
            z[0], z[leaf] = z[leaf], z[0]
            j = words.index(tuple(z))
            bias = (e[i] - e[j]) / 2
            freq = iv.sqrt(g**2 + bias**2)
            carrier = iv.exp(-iv.j * d * (e[i] - bias + g))
            term = iv.j * iv.sin(d * freq) * (g * v[j] - bias * v[i]) / freq
            out.append(carrier * (iv.cos(d * freq) * v[i] + term))
        v = out
    return [iv.exp(-iv.j * d * b) * x for b, x in zip(e, v, strict=True)]


def test_residuals():
    s, _ = r.apparatus()
    words = s.words
    mirror = [words.index(tuple(4 - x if x != 5 else 5 for x in w)) for w in words]
    for t, panel in [*DATA["bracket"].items(), ("1", DATA["native"])]:
        q = [iv.mpf(str(x)) for x in panel["lines"]]
        assert q[0] > 0.19 and q[-1] < 3.5
        assert all(a < b for a, b in combinations(q, 2))
        roots = [iv.exp(-iv.j * b) for b in q]
        _, cols = r.modes(s, float(t))
        basis = []
        for ray, root in zip(cols.T, roots, strict=True):
            v = [iv.mpc(str(z.real), str(z.imag)) for z in ray]
            basis.append(v)
            assert abs(sum(abs(z) ** 2 for z in v) - 1) < 1e-11
            u = local_sweep(words, iv.mpf(t), v)
            assert all(abs(a - root * b) < 1e-11 for a, b in zip(u, v, strict=True))
        assert all(abs(a - b) > 0.04 for a, b in combinations(roots, 2))
        for i, sign in ((0, 1), (5, -1)):
            assert all(abs(roots[i] - z) > 0.75 for j, z in enumerate(roots) if i != j)
            assert all(
                abs(basis[i][j] - sign * basis[i][k]) < 1e-9
                for j, k in enumerate(mirror)
            )
        # The phase of each vector is immaterial to the magnitude.
        a = sum(
            (v.real - iv.j * v.imag) * z
            for v, z, w in zip(basis[0], basis[5], words, strict=True)
            if w[1] == 4
        )
        assert 2 * abs(a) ** 2 > 0.0000417
        gap = q[-1] - q[0] - iv.pi
        if t == "1":
            assert gap > 0.086
        elif t == r.ENDS[0]:
            assert gap < -3e-8
        else:
            assert gap > 3e-8
    assert list(DATA["bracket"]) == list(r.ENDS)
    assert 4 * 3.65 * 2e-8 / 0.74 + 1e-7 < 0.0000417 - 0.00004


def test_fringe():
    check(r.read(), DATA)
    w = DATA["native"]
    a, b, u, v = w["odd"]
    cross = b - a + 1j * (u - v)
    assert max(abs((a + b) / 2 - w["marked"]), abs((u + v) / 2 - w["marked"])) < 1e-13
    assert v - u > 4e-5
    assert abs(abs(cross) - w["swap"]) < 1e-13
    assert abs(w["transition"] - abs(cross) ** 2 / 2) < 1e-16
    assert (abs(cross) - 2 * np.sqrt(2) * 1e-6) ** 2 / 2 > 7.5e-10


def test_bridge_rotation():
    s, full = r.apparatus()
    h = full._generator(())
    b = full._generator((4,)) - h
    for t in [*map(float, r.ENDS), 1.0]:
        q, x = r.pair(s, full, t)
        lifted = x * np.exp(-2j * q[[0, 5]])
        incoming = x.copy()
        for layer in full.layers[:2]:
            incoming = expm(-1j * t * full._generator(layer)) @ incoming
        np.testing.assert_allclose(
            expm(-1j * t * h) @ incoming, lifted, atol=1e-13, rtol=0
        )
        off = np.vdot(x[:, 0], lifted[full.swaps[4], 1])
        for scale in (0, 0.001, 0.5, 1):
            result = expm(-1j * t * (h + scale * b)) @ incoming
            g = t * scale * np.pi / 4
            assert (
                abs(
                    np.vdot(x[:, 0], result[:, 1])
                    - 1j * np.sin(g) * np.exp(-1j * g) * off
                )
                < 1e-13
            )
            assert (
                abs(
                    np.vdot(result[:, 0], result[full.swaps[4], 1])
                    - np.vdot(lifted[:, 0], lifted[full.swaps[4], 1])
                )
                < 1e-13
            )

"""Check signed duration derivatives and the unlimited positive timing obstruction."""

import json
from mpmath import iv
import numpy as np
from sympy import I, Matrix

from . import metric_contact as m
from .history_check import compare


def test_receivers_and_order():
    d = json.loads(m.OUT.read_bytes())
    compare(
        m.read(),
        d,
        (
            "repeat",
            "hit",
            "dxy",
            "EFS",
            "directional",
            "odd_upper_moving",
            "guaranteed_difference",
        ),
    )
    h, k = (d["cases"][key] for key in ("h", "k"))
    for row in (h, k):
        assert row["repeat"][0] == row["repeat"][1]
    a, b, c = (
        d["cases"][key]["directional"] for key in ("moving", "stationary", "erased")
    )
    assert a[0] - b[0] > 124900000 and a[1] < b[1] and a[2] < b[2] and c[0] < b[0]
    for key, inner in (("low", 0.0959624627), ("high", 2 / 3)):
        data = d["cases"][key]
        score = np.array(data["EFS"]) / d["unit"]
        np.testing.assert_allclose(
            score, [1 / 3 + 2 * inner, 0, 1 / 3], atol=1e-9, rtol=0
        )
    # Four local measurements feeding the stationary proof can each have
    # error 1e-5 in repeat probability. A conservative interval check.
    lo, hi = [], []
    for row in (h, k):
        p = 3 - 4 * np.array(row["repeat"][0]) / d["unit"]
        lo.append(p - 0.000041)
        hi.append(p + 0.000041)
    assert (
        np.min((2 * lo[0] + 3 * lo[1]) / 5 - (np.sqrt(hi[0]) + np.sqrt(hi[1])) ** 2 / 4)
        > 0.0012
    )


def contacts(p):
    t = np.eye(p.shape[-1]) - (1 + 1j) * p
    gates = [t[0] @ t[2], t[1] @ t[3]]
    prefix = np.eye(p.shape[-1])
    history = []
    for n in range(4):
        history.extend(
            prefix.conj().T @ p[j] @ prefix for j in ((3, 1) if n % 2 else (0, 2))
        )
        prefix = gates[n % 2] @ prefix
    return t, gates, history


def test_derivatives_every_input():
    # Exact dyadic arrays. Independently compare both centred currents with
    # the pulls of each of the four undisturbed visits and the opened orders.
    words = np.arange(243).reshape((3,) * 5)
    eye = np.eye(243)
    p = np.array([(eye - eye[words.swapaxes(j, j + 1).ravel()]) / 2 for j in range(4)])
    t, (a, b), history = contacts(p)
    o0, i0, o1, i1, o2, i2, o3, _ = history
    q, qp = -o0 + i0 + i1 + 2 * o2, -o1 + i1 + i2 + 2 * o3
    assert np.array_equal(q, p[2] + 2 * t[2].conj().T @ p[1] @ t[2])
    assert np.array_equal(qp, a.conj().T @ (p[1] + 2 * t[1].conj().T @ p[2] @ t[1]) @ a)
    assert np.array_equal(a, t[2] @ t[0])
    # Basis variations and 16 times the v=3/5 setting.
    for f, g, w in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (25, -9, 15)):
        target = (f - g) * (q + qp) / 2 + w * (q - qp) + 2 * g * p[2]
        response = (
            (f + g) * a @ p[2]
            + (f - g + 2 * w) * t[0] @ p[1] @ t[2]
            + (f - g - 2 * w) * t[2] @ p[1] @ t[0]
        )
        assert np.array_equal(a.conj().T @ response, target)
    ids = m.SITE
    columns = np.array([x[np.ix_(ids, ids)].ravel() for x in history])
    scaled = 128 * np.c_[columns.real, columns.imag]
    assert np.array_equal(scaled, scaled.astype(int))
    assert Matrix(scaled.astype(int)).rank() == 8
    # Verify the characteristic polynomial exactly, using multiply by 4
    # to remove dyadic denominators from the 5x5 matrix.
    small = (b @ a)[np.ix_(ids, ids)]
    assert np.array_equal(np.rint(4 * small), 4 * small)
    exact = Matrix((4 * small.real).astype(int)) + I * Matrix(
        (4 * small.imag).astype(int)
    )
    assert exact.charpoly().all_coeffs() == [
        1,
        -4 + 10 * I,
        -52 - 40 * I,
        208 - 160 * I,
        256 + 640 * I,
        -1024,
    ]


def test_interval_proof():
    # A v = lambda B† v. The first four rows fix v from v[0]=1.
    c, d = iv.mpc(1, -1) / 2, iv.mpc(1, 1) / 2

    def sq(z):
        return z.real**2 + z.imag**2

    def vector(sign):
        u = (5 + sign * iv.sqrt(5)) / 8
        w = iv.mpc(sign * iv.sqrt(1 - u**2), -u)
        a = (w - c) / d
        b = (d + c * a - w * d * a) / (w * c)
        e = (w * (c * a + d * b) - c * b) / d
        h = (d * b + c * e - w * d * e) / (w * c)
        v = [iv.mpc(1), a, b, e, h]
        length = iv.sqrt(sum(map(sq, v)))
        return [z / length for z in v]

    def turn(v, j):
        z = list(v)
        a, b = v[j : j + 2]
        z[j : j + 2] = [a * c + b * d, a * d + b * c]
        return z

    def odd(v, j):
        return sq(v[j] - v[j + 1]) / 2

    def activated(v):
        t = turn(turn(v, 0), 2)
        return [odd(v, 0), odd(v, 2), odd(t, 3), odd(t, 1)]

    def directional(v):
        return odd(v, 2) + 4 * odd(turn(v, 2), 1) + odd(turn(v, 0), 1) / 4

    h, k = vector(-1), vector(1)
    for i, (u, v) in enumerate(zip(activated(h), activated(k), strict=True)):
        margin = (2 * u + 3 * v) / 5 - (iv.sqrt(u) + iv.sqrt(v)) ** 2 / 4
        assert margin > iv.mpf("0.001335" if i % 2 else "0.005139")
    arm = [
        (x + iv.mpc(-12, 5) / 13 * y + iv.sqrt(iv.mpf(2) / 5)) / 2
        for x, y in zip(h, k, strict=True)
    ]
    change = directional(arm) - (2 * directional(h) + 3 * directional(k)) / 5
    assert change > iv.mpf("0.0124909") and change < iv.mpf("0.0124911")

"""Fourteen comparisons determining the local extension of the impulse charge."""

import json
import numpy as np
from . import pair_ruler as r
from . import mechanical_wall as w


def marker_probes():
    a, b, c, _, d = np.tril(np.ones((5, 6)))
    return np.array([a, b, c, d, b + c, b + 1j * c])


def native_layers():
    receipt = json.loads(r.OUT.read_bytes())
    u = (
        np.asarray(receipt["impulse_real"]) + 1j * np.asarray(receipt["impulse_imag"])
    ) / receipt["amplitude_denominator"]
    return u[1], u[2] @ u[1].conj().T


def test_calibration():
    for first, u in zip((1, 0), native_layers(), strict=True):
        other = native_layers()[first]
        readings = []
        rows = []
        for a in marker_probes():
            norm = np.vdot(a, a).real
            sweep = np.vdot(a, other @ u @ a)
            readings.append(2 * norm - 2 * ((1 - 1j) * sweep).real)
            # Coefficients in the real quadratic form for each local role.
            d = np.diff(a)
            cross = 0j
            for j in range(1, 5):
                active = j if j % 2 == first else j - 1
                idle = 2 * j - 1 - active
                cross += d[active].conjugate() * d[idle]
            rows.append(
                [
                    abs(d[0]) ** 2,
                    abs(d[-1]) ** 2,
                    np.sum(abs(d[first::2]) ** 2),
                    np.sum(abs(d[1 - first :: 2]) ** 2),
                    cross.real,
                    cross.imag,
                ]
            )
        assert abs(abs(np.linalg.det(rows)) - 1) < 1e-12
        assert readings == [2, 2, 2, 2, 5, 5 if first else 3]


def local(z, first):
    # Fresh trials, one random common basis for each stop.
    def odd(x):
        return 1 - 2 * w.SAME @ w.terminal(x)

    h = odd(z)
    q = [2 * h[0]]
    for j in range(1, 5):
        a = j if j % 2 == first else j - 1
        q.append(h[a] + 2 * odd(w.turn(z, (a,)))[2 * j - 1 - a])
    return np.array([*q, 2 * h[-1]])


def test_local_readings():
    for first, u in zip((1, 0), native_layers(), strict=True):
        for a in marker_probes():
            v = a / np.linalg.norm(a)
            z = np.zeros((729, 1), complex)
            z[r.IDS, 0] = v
            f = native_layers()[first] @ u
            predicted = 2 - 2 * ((1 - 1j) * np.vdot(v, f @ v)).real
            assert abs(local(z, first).sum() - predicted) < 1e-13
    for word in ("010020", "012000"):
        z = np.eye(729)[:, [int(word, 3)]]
        direct = local(z, 1)
        later = local(w.turn(z, w.A), 0)
        if word == "010020":
            initial, final = [1] * 6, [0.5, 1.5, 1, 1, 1.5, 0.5]
        else:
            initial = final = [1, 1.5, 1.5, 1, 0, 0]
        np.testing.assert_allclose(direct, initial, rtol=0, atol=1e-13)
        np.testing.assert_allclose(later, final, rtol=0, atol=1e-13)
        assert abs(direct.sum() - later.sum()) < 1e-13


def test_roles_matter():
    # A zero-sum redistribution stays positive and respects global reflection.
    x = np.array([[1, -1, 0], [0, 1, -1]], complex)
    p = np.array([np.outer(v, v) / 2 for v in x])
    t = np.eye(3) - (1 + 1j) * p[0]
    q = p[0] + 2 * t.conj().T @ p[1] @ t
    for sign in (-1, 1):
        assert np.linalg.eigvalsh(q + sign * p[0]).min() > -1e-14
    # With 12,34 active, credit the outer holder at the inner one's expense.
    source = dict(r.six.launches())
    change = source["middle"] - source["dephased"]
    dp = np.trace(r.six.P @ change, axis1=-2, axis2=-1).real
    delta = np.array([0, dp[1], -dp[1], -dp[3], dp[3], 0])
    assert delta.sum() == 0 and np.array_equal(delta, delta[::-1])
    assert np.isclose((r.six.COUNTS @ delta)[0] / 4, -0.75)

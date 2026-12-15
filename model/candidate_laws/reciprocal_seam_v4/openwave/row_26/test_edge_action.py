"""Independent checks of the incidence action and the ordered contact programme."""

import json
from itertools import permutations
import numpy as np
import sympy as s

from . import edge_action as a


def test_native_replay_and_exact_pencil():
    assert a.report() == json.loads(a.OUT.read_bytes())
    d = s.Matrix(a.D.astype(int))
    b = d.T * d
    low = s.Matrix(6, 6, lambda i, j: b[i, j] if i > j else 0)
    h = s.eye(6) + s.I * (low - low.T) / 2
    x = s.symbols("x")
    det = (2 * h - x * b).det(method="domain-ge")
    assert (
        s.expand(det)
        == 7 * x**6 - 96 * x**5 + 393 * x**4 - 640 * x**3 + 381 * x**2 - 32 * x - 5
    )
    assert s.gcd(det, s.diff(det, x)) == 1
    assert s.Poly(det, x).count_roots(-s.oo, 0) == 1
    assert b.det() == 7 and h.det() == -s.Rational(5, 64)
    f = s.eye(7)
    for j in range(6):
        e = d[:, j]
        f = (f - (1 + s.I) * e * (e.T * f) / 2).expand()
    c = b / 2 - s.I * h
    assert (c - (s.eye(6) * (1 - s.I) + low)).expand() == s.zeros(6)
    assert (s.eye(7) - d * c.inv() * d.T - f).expand() == s.zeros(7)
    np.testing.assert_allclose(np.array(f, complex), a.F, atol=1e-14)


def test_action_slope_and_change_in_turn_angle():
    o, v, w = a.modes()
    assert o[-1] > np.pi and o[-2] < np.pi
    b, h = a.pencil()
    np.testing.assert_allclose(v.conj().T @ v, np.eye(7), atol=2e-14)
    np.testing.assert_allclose(a.local_traces(v), w, atol=2e-14)
    for k in range(1, 7):
        np.testing.assert_allclose(
            (h - b / 2 / np.tan(o[k] / 2)) @ w[:, k], 0, atol=1e-13
        )
        assert (
            abs(np.linalg.norm(a.D @ w[:, k]) ** 2 / (4 * np.sin(o[k] / 2) ** 2) - 1)
            < 1e-13
        )
        for j in (0, 4, 5, 6):
            h0, b0 = a.beat(v[:, k], j, 0)
            _, b1 = a.beat(v[:, k], j, 1)
            _, b2 = a.beat(v[:, k], j, 2)
            assert min(h0) >= 0 and max(h0) <= 1
            assert abs(b1 / b0 - np.exp(1j * o[k])) < 2e-14
            assert abs(b2 - b1 * b1 / b0) < 2e-14
    for angles in (a.ANGLES, np.linspace(0.85, 1.83, 6)):
        o, v, w = a.modes(angles=angles)
        p, y = a.replay(v, angles)
        np.testing.assert_allclose(y, v * np.exp(-1j * o), atol=2e-14)
        np.testing.assert_allclose(
            p, abs(w) ** 2 / (2 * np.sin(angles[:, None] / 2) ** 2), atol=1e-14
        )
        # Vary the actual forward unitary, independently of the action pencil.
        for j in range(6):

            def phases(t):
                _, u = a.replay(np.eye(7), angles + t * np.eye(6)[j])
                return np.sort(
                    (-np.angle(np.linalg.eigvals(u)) + 1e-8) % (2 * np.pi) - 1e-8
                )

            dt = 1e-5
            np.testing.assert_allclose(
                (phases(dt) - phases(-dt)) / (2 * dt), p[j], atol=3e-10, rtol=0
            )


def test_all_orders_same_modes_different_motion():
    angles = np.linspace(0.7, 1.7, 6)
    o, u, w = a.modes(angles=angles)
    p, y = a.replay(u, angles)
    _, f = a.replay(np.eye(7), angles)
    changed = 0
    for perm in permutations(range(6)):
        i = list(perm)
        d = a.D[:, i]
        t = angles[i]
        k, v, _ = a.modes(d, t)
        q, y = a.replay(v, t, d)
        np.testing.assert_allclose(k, o, atol=3e-14)
        np.testing.assert_allclose(y, v * np.exp(-1j * k), atol=3e-14)
        np.testing.assert_allclose(q, p[i], atol=3e-14)
        _, g = a.replay(np.eye(7), t, d)
        changed += np.max(abs(abs(f) ** 2 - abs(g) ** 2)) > 1e-3
    assert changed > 360
    # Change the tree into a star, measuring the same six angles.
    star = np.eye(7)[0, :, None] - np.eye(7)[:, 1:]
    k, _, _ = a.modes(star, angles)
    assert np.linalg.norm(k - o) > 0.1


def test_time_action_requires_one_correct_transition():
    b, h = a.pencil()
    c = b / 2 - 1j * h
    q = np.linalg.solve(c, -c.conj().T)
    w = a.local_traces(np.eye(7))
    np.testing.assert_allclose(q @ w, w @ a.F, atol=1e-14)

    def r(x, y):
        return b @ (x + y) / 2 - 1j * h @ (y - x)

    def gradient(x, y, z):
        return -1j * h @ (z - x) / 2 + b @ (x + 2 * y + z) / 4

    x = w[:, 3]
    y = q @ x
    z = q @ y
    np.testing.assert_allclose(gradient(x, y, z), 0, atol=1e-14)
    np.testing.assert_allclose(gradient(x, -x, x), 0, atol=1e-14)
    assert np.linalg.norm(r(x, -x)) > 0.1
    g = gradient(x, y, -x)
    np.testing.assert_allclose(2 * g, r(x, y) + r(y, -x), atol=1e-14)

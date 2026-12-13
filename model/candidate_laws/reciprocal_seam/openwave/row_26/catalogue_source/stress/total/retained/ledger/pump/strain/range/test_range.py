"""Independent free pulse sums, finite sample limits and the general tangent."""

from fractions import Fraction as Q
import json
import numpy as np
from sympy import symbols, eye, zeros, cancel, Poly

from . import read as r


def test_samples():
    assert r.run() == json.loads((r.HERE / "readings.json").read_bytes())
    # At the first attenuation, tail plus equal per-wait increment errors.
    epsilon = Q(1, 50000) * 2 + Q(5, 2) * 3 * Q(2, 3) ** 37
    assert epsilon < Q(43, 1000000)
    assert 9 * epsilon / (1 - Q(9, 2) * epsilon) < 10 * epsilon
    assert (
        epsilon + (1 + 10 * epsilon) * epsilon + Q(36, 1000) * 10 * epsilon
        < Q(12, 5) * epsilon
    )
    assert 4 * epsilon < Q(r.shortcut(Q(3, 2))[0])


def test_time_series():
    _, C, A = r.pump.chart()
    c = np.array(C, float)
    for right in [False, True]:
        # Two artificial completions. Add columns only on the cut boundary
        # of the local chart. Three receiver stencils remain identical.
        a = np.diag(np.array(A, float))
        if right:
            missing = -c.sum(axis=1)
            c = np.column_stack([c, missing])
            a = np.r_[a, abs(missing).sum() / 6]
        launches = np.zeros((c.shape[0], 3))
        for j, k in enumerate(r.CONTACTS):
            launches[k, j] = c[k, r.FACES[j]]
        e = np.column_stack((launches, c[:, r.FACES]))
        b = np.zeros((c.shape[1], 6))
        free = np.zeros((3, 6))
        side = np.zeros(6)
        for n in range(1, 37):
            b -= (c.T @ e) / a[:, None] / 3
            change = c @ b / 3
            free -= (2 / 3) ** n * launches.T @ change
            side -= (2 / 3) ** n * b[2] / 3
            e += change
        # The raw electrical return and shared magnetic reading reconstruct
        # the interior transfer without the other three magnetic receivers.
        t = np.linalg.inv(np.array(r.H, float) + 1.5 * np.eye(3))
        for k, (measures, hub) in enumerate(
            [(free[:, :3], side[:3]), (free[:, 3:], side[3:])]
        ):
            if k:
                right_inverse = np.linalg.inv(np.array(r.H, float))
                measures, hub = measures @ right_inverse, hub @ right_inverse
            v = 1.5 * measures.sum(axis=1) / (1 - 1.5 * hub.sum())
            np.testing.assert_allclose(
                measures + np.outer(v, hub), t, atol=1e-5, rtol=0
            )
        x = free[:, :3]
        np.testing.assert_allclose(free[:, 3:], x @ np.array(r.H, float), atol=1e-12)
        residual = x[0, 2] - x[0, 1] * x[1, 2] / x[1, 1]
        lo, hi = map(Q, r.shortcut(Q(3, 2)))
        assert lo - 1e-5 < residual < hi + 1e-5


def test_all_nine_first_variations():
    s, t = symbols("s t")
    for j in range(9):
        delta = zeros(3)
        delta[j] = 1
        a = r.H + s * eye(3) + t * delta
        u = a.adjugate()
        inv = u[0, 0] * u[1, 1] / (u[0, 1] * u[1, 0])
        assert cancel(inv.subs(t, 0) - (s + 6) ** 2 + 1) == 0
        slope = cancel((s + 6) * inv.diff(t).subs(t, 0))
        assert Poly(slope, s).degree() <= 3

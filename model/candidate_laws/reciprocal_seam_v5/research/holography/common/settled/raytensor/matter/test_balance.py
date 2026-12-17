"""Independently evaluate entropy, spatial area and clock inputs at the pole."""

import json
from fractions import Fraction as Q
from math import log2, pi, sqrt

import numpy as np

from .. import panel, screen
from . import pole


def test_signed_entropy_transfer():
    y, a, k = screen.check(np.asarray(json.loads(screen.SITES.read_text())))
    # Only the central aperture. The gain is applied before the gate.
    mask = screen.ticket(y)[:, 0] / (3 * pi)
    v, w, _ = panel.design()
    R = screen.RADIUS[0]
    assert R == 1 / 8
    aperture = R**4 * sqrt(1 - R**2)
    for cfg in panel.settings():
        passed, vec = panel.observe(cfg, False)
        d = float(cfg.gain)
        f = vec @ vec / 6 - (v @ vec) ** 2
        assert abs(w @ f) < 1e-15
        assert abs((passed / d) ** 2 - (vec @ vec) / d**2) < 1e-14
        response = k @ (w * f)
        for epsilon in (1 / 36, 1 / 72, -1 / 51, 0):

            def entropy(p):
                return -p * log2(p / 2) - (1 - p) * log2(1 - p)

            dif = np.array(
                [
                    entropy(0.5 + epsilon * q) - entropy(0.5 - epsilon * q)
                    for q in response
                ]
            )
            L = (mask * a) @ dif / (2 * d**2)
            x = 4 * epsilon / (21 * pi)
            required = x * (passed / d) ** 2 * aperture / 30
            assert abs(L - required) < 4e-16
            assert abs(L - epsilon * ((a * mask) @ response) / d**2) < 4e-16
            if epsilon:
                assert abs(3 * pi * L - required) > 1e-10


def test_rest_and_one_tilt_identify_the_two_coefficients():
    # Independent rational reconstruction for a free polar ruler value.
    v = pole.RAY
    q = Q(11, 10000)
    normals = [f.normal for f in panel.settings()]
    for w in (Q(1), Q(10, 9), Q(997, 1000)):

        def values(a, b, w=w):
            result = []
            for t, *space in normals:
                z = pole.dot(v, space)
                # The coefficients of the physical Hessian are f/w^4 and b/w^8.
                result.append(q * (a / w**4 * (t * t + z * z) + 2 * b / w**8 * t * z))
            return result

        target = values(w**4, w**8)
        assert all(
            Q((n[0] + pole.dot(v, n[1:])) ** 2) * q == t
            for n, t in zip(normals, target, strict=True)
        )
        assert pole.compare(target, q)["null_residual"] == 0
        matrix, held = pole.recover(target)
        assert held == target[-1]
        ray = (Q(1), *v)
        assert matrix == tuple(q * ray[i] * ray[j] for i, j in panel.interval.MONOMIALS)
        # Rest plus a perpendicular direction cannot recover momentum.
        wrong = values(w**4, 2 * w**8)
        assert target[0] == wrong[0] and target[5] == wrong[5]
        assert target[1] != wrong[1]
        # For a nonorthogonal tilt branch solve the two actual linear equations.
        a, b = values(1, 0), values(0, 1)
        f = target[0] / a[0]
        assert b[0] == 0 and b[1] != 0
        assert f == w**4 and (target[1] - a[1] * f) / b[1] == w**8
        bad = values(Q(1), w**4)
        assert bad == [t / w**4 for t in target]


def test_ten_readings_do_not_fix_an_even_background():
    # The full tensor statement from a difference also needs its even part.
    n = [np.asarray(cfg.normal, float) for cfg in panel.settings()]
    u = np.r_[1, np.array(pole.RAY, float)]
    B = np.outer(u, u) / 200
    even = np.diag([0.4, 0.3, -0.2, 0.1])
    obs = np.array([[a @ (even + i * B) @ a for a in n] for i in (1, -1)])
    s = np.array([a @ B @ a for a in n])
    np.testing.assert_allclose((obs[0] - obs[1]) / 2, s, rtol=0, atol=2e-16)
    assert max(abs(obs[0] - s)) > 0.3

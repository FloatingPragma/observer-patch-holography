"""Check the six-holder inversion, its precision and a missed ruler change."""

import json
from mpmath.ctx_iv import MPIntervalContext
import numpy as np
from . import bearing_drift as d


def test_readings():
    new = d.read()
    old = json.loads(d.OUT.read_bytes())
    assert new["chart"] == old["chart"] and new["actual_crossings"] is None
    for key in (
        "currents",
        "weights",
        "hold",
        "hidden",
        "nominal_pitch",
        "fifth_shift",
    ):
        np.testing.assert_allclose(new[key], old[key], atol=2e-8, rtol=0)
    for arm, rows in new["local"].items():
        for j, row in enumerate(rows):
            for probe in row:
                np.testing.assert_allclose(
                    row[probe], old["local"][arm][j][probe], atol=2e-13, rtol=0
                )
            k, w = d.survey.invert(row)
            assert abs(k - d.PITCH[j]) < 1e-10
            assert abs(w - np.arccos(0.5 + 0.5 * np.cos(k))) < 2e-9
            assert (
                max(abs(x - 0.5 * np.sin(k) / np.sin(w)) for x in new["currents"][j])
                < 1e-9
            )
    for a, b in zip(new["synthetic"], old["synthetic"], strict=True):
        for name in a:
            np.testing.assert_allclose(a[name], b[name], atol=2e-8, rtol=0)
        g, n, z, h, p, spoiled = a["profile"]
        np.testing.assert_allclose(
            a["reconstructed"],
            [0.6 * g, 0.4 * n, 0.4 * z, 0.4 * h, 0.4 * p],
            atol=2e-8,
            rtol=0,
        )
        if spoiled:
            assert abs(a["held_error"]) > 0.0126
        else:
            assert abs(a["held_error"]) < 2e-9


def test_precision():
    # Bound right inverse residual R=A W-I in interval arithmetic. W is
    # the exact decimal matrix obtained from a floating point inverse.
    iv = MPIntervalContext()
    iv.dps = 35
    Q = iv.mpf
    dx = Q([-1, 1]) * Q("1e-7")
    grid = d.PITCH
    ws = np.arccos(0.5 + 0.5 * np.cos(grid))
    vs = 0.5 * np.sin(grid) / np.sin(ws)
    A = d.design(grid, ws, vs)
    W = np.linalg.inv(A[:5])
    assert abs(W[0]).sum() < 7.542
    assert abs(A[-1] @ W).sum() < 1.141

    def norm(row):
        return sum(abs(x) for x in row)

    for i, (k, w, v) in enumerate(zip(grid, ws, vs, strict=True)):
        k, w, v = [Q(str(y)) + dx for y in (k, w, v)]
        b = -3 / (k * v)
        row = [1, b * w, b, b / iv.sin(w), b * (1 - iv.cos(k)) / iv.sin(w)]
        u = [sum(row[r] * Q(str(W[r, c])) for r in range(5)) for c in range(5)]
        if i < 5:
            u[i] -= 1
            assert norm(u) < Q(".002")
        else:
            assert norm(u) < Q("1.142")
    # With just the first four bearings, two profiles coincide in the linearization.
    hidden = np.asarray(json.loads(d.OUT.read_bytes())["hidden"])
    assert abs(hidden[0] - 1) < 1e-12
    assert max(abs(A[:4] @ hidden)) < 1e-7
    assert A[4] @ hidden < -1.266
    assert np.linalg.matrix_rank(A[:4, 1:]) == 4


def test_common_momentum_rescaling_is_unseen():
    x, weights = np.polynomial.legendre.leggauss(32)
    x = (x + 1) / 2
    c = 1 + 0.4 * x * x * (1 - x**2)
    r = x / c
    ell = 1 / c
    # local canonical momenta all multiply by c with the rim unchanged.
    for k in d.PITCH:
        y = r * c * k / k
        factor = 3 * ell * y**3 / r
        assert abs(weights @ factor / 2 - 1) < 1e-13
    assert 1.5 * weights @ (ell * r * r) < 0.9

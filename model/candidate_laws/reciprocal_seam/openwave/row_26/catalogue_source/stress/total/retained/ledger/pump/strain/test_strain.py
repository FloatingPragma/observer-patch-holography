"""Compare the electric estimator with an independent full quadratic energy."""

from fractions import Fraction as Q
import json
import math

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump.strain import (
    read as r,
)


def test_replay():
    rows = r.run()
    assert rows == json.loads((r.HERE / "readings.json").read_text())
    tab = rows["tests"]
    assert tab["outer"] == tab["original"]
    assert tab["balanced"]["negative"] != tab["balanced"]["positive"]
    assert tab["one_seam"]["minus_clock_work_derivative"] == "-361/10"
    assert tab["opposite_faces"]["ratio"] == ["511/384"] * 2


def test_individual_gains():
    p, c, a = r.pump.chart()
    _, d = r.pump.drives(c, a)
    # An independent two-face reduction uses the disjoint six-edge rims.
    for delta in [Q(1, 16), Q(-1, 16), Q(3, 100)]:
        # At a single second count a gain change can hide the whole signal.
        h = 1 + delta
        g = (3 * h - 2) / (h * h)
        assert -38 * h * (2 - Q(2, 3) * g * h) == -Q(152, 3)
        for test, h, k, g in (
            ("uniform_magnetic", 1 + delta, 1 + delta, 1),
            ("opposite_faces", 1 + delta, 1 - delta, 1),
            ("balanced", 1 + delta, 1 + delta, 1 / (1 + delta)),
        ):
            xs, ratio, _ = r.score(p, c, a, d, test, delta)
            assert xs[0] == -19 * (h + k)
            assert ratio == 2 - Q(2, 3) * g * (h * h + k * k) / (h + k)


def test_support_and_degeneracy():
    # Three canonical oscillators. The first two have equal frequency.
    # The last two carry identical backgrounds on both preparations.
    theta = math.acos(2 / 3)
    v = math.sqrt(5)
    J = np.kron(np.eye(3), [[0.0, 1.0], [-1.0, 0.0]])
    H = np.diag([3 * theta] * 4 + [2.0, 2.0])

    def flow(G):
        # Direct power series on these small bounded matrices.
        B = J @ G / 3
        assert np.linalg.norm(B, ord=np.inf) < 2
        X = np.eye(6)
        S = X.copy()
        for n in range(1, 41):
            X = X @ B / n
            S += X
        return S

    initial = np.array([0.0, -114 / v, 0.0, 0.0, 0.0, 0.0])
    moments = (
        sum(
            float(p)
            * np.outer(
                [m / 3 + n, (-2 * m - m / 3 - n) / v],
                [m / 3 + n, (-2 * m - m / 3 - n) / v],
            )
            for m, n, p in r.pump.MIX
        )
        * v
        / 9
    )
    assert np.allclose(moments, np.eye(2) * 722 / v)

    def ratio(G):
        M = flow(G)
        x = M @ initial
        return (M @ x)[0] / x[0]

    rng = np.random.default_rng(77348)
    for _ in range(6):
        D = rng.normal(size=(6, 6))
        D = (D + D.T) / 2
        for K in [D, D @ J @ H - H @ J @ D]:
            h = 1e-5
            slope = (ratio(H + h * K) - ratio(H - h * K)) / (2 * h)
            reading = 3249 * slope / 5
            expected = -np.trace(moments @ K[:2, :2]) / 2
            assert abs(reading - expected) < 2e-6

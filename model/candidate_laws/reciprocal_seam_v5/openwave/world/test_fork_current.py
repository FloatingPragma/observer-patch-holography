"""Electrical and exchange records on successive and uniformly phase-averaged forks."""

from itertools import combinations
from math import acos, ceil, pi

import numpy as np
from flint import acb_mat, arb, arb_mat, ctx

from . import fork as f
from . import fork_bounds as fb

LAYERS = ((0,), (1,), (2, 3))
DISTAL = ((f.A, f.B, f.C, f.D), (f.B, f.D), (f.D,), (f.C,))


def _diag(v, op):
    m = fb.adj(v) * op * v
    return [m[i, i].real for i in range(v.ncols())]


def _observations(v):
    """One row per exchange, unequal pair and electric presence at each layer entry."""
    exchange, unequal, fields = [], [], []
    for layer in LAYERS:
        fields.extend(_diag(v, fb.mask(side)) for side in DISTAL)
        for j in layer:
            i, k = f.EDGES[j]
            flip = {i: k, k: i}
            swap = acb_mat(20, 20)
            both_empty = acb_mat(20, 20)
            for a, (p, h) in enumerate(fb.BASIS):
                b = fb.INDEX[flip.get(p, p), flip.get(h, h)]
                swap[b, a] = 1
                both_empty[a, a] = int(a == b)
            eye = fb.mask(range(5))
            exchange.append(_diag(v, eye - swap))
            unequal.append(_diag(v, eye - both_empty))
        v = fb.matrix([f.EDGES[j] for j in layer], -3) * v
    return arb_mat(exchange + unequal + fields)


def test_second_sweep_has_distinct_action_and_occupancy():
    with ctx.workprec(160):
        u, start = fb.inputs(-3)
        first = _observations(start)
        second = _observations(u * start)
        for j in range(4):
            for h in range(4):
                assert abs(first[j, h] - first[4 + j, h]) < 1e-25
            assert second[j, 0] - second[j, 2] > arb("0.066")
        assert second[3, 0] - second[3, 2] > 0 and second[7, 0] - second[7, 2] < -arb(
            "0.249"
        )
        # After its second visit, only EA then AB has newly changed at a layer entry.
        for j in (12, 16, 17):
            assert second[j, 0] - second[j, 2] > arb("0.030")
        s = 1 - first[1, 2]
        score = (second[2, 0] - second[2, 2]) / (s / 2) + (
            second[3, 0] - second[3, 2]
        ) / (s / 2 + (1 - s) ** 2)
        assert abs(score - arb("0.5042296")) < 1e-6


def _wait(z):
    pmf = np.ones(1)
    for a, b in combinations(z, 2):
        assert abs(a - b) > arb("0.001395")
        t = a / b
        n = ceil(pi / (2 * acos(float(t.real))))
        c = (t**n).real
        assert c < 0
        w = 1 / (2 * (1 - c))
        assert w > 0 and 1 - 2 * w > 0
        assert abs(w + (1 - 2 * w) * t**n + w * t ** (2 * n)) < 1e-28
        rounded = round(float(w) * 2**40) / 2**40
        assert abs(w - rounded) < arb(1) / 2**41
        draw = np.zeros(2 * n + 1)
        draw[::n] = [rounded, 1 - 2 * rounded, rounded]
        pmf = np.convolve(pmf, draw)
    assert len(pmf) == 3461
    return pmf


def test_stationary_recovery_and_positive_exclusion():
    with ctx.workprec(192):
        u, start = fb.inputs(-3)
        z, left, right = u.eig(left=True, right=True)
        pmf = _wait(z)
        assert (right * left).contains(fb.mask(range(5)))
        amplitude = left * start
        mass = arb_mat(
            [[abs(amplitude[i, j]) ** 2 for j in range(4)] for i in range(20)]
        )
        modes = _observations(right)
        responses = modes * mass
        blind = responses * arb_mat([[3], [4], [-3], [-4]])
        for i in range(20):
            assert blind[i, 0] > arb("0.0019")
        for i in range(4):
            assert blind[i, 0] > arb("0.82")
            assert blind[i + 4, 0] > arb("0.024")
            for j in (12, 16):
                assert all(
                    abs(responses[8 + i, h] - responses[j + i, h]) < 1e-28
                    for h in range(4)
                )
        # Use A's three incident fields only. BD does not enter the inversion.
        table = responses.tolist()
        local = arb_mat([[1] * 4, table[8], table[9], table[11]])
        assert local.det() > arb("0.000004")
        predictions = arb_mat([[0, 1, 0, 1], table[10]]) * local.inv()
        for row, gain, printed in zip(
            predictions.tolist(),
            [63, 11],
            [
                ["-26.95526886", "40.74082069", "4.64491976", "-17.12015538"],
                ["0.87599925", "-3.46673886", "2.77383810", "4.46295102"],
            ],
            strict=True,
        ):
            assert sum(map(abs, row[1:])) < gain
            assert all(
                abs(x - arb(y)) < 5e-9 for x, y in zip(row, printed, strict=True)
            )

        # One prior unread E question destroys even the held BD forecast.
        branches = [left * fb.mask(side) * u * start for side in ([f.E], range(4))]
        weights = arb_mat(
            [
                [sum(abs(a[i, j]) ** 2 for a in branches) for j in range(4)]
                for i in range(20)
            ]
        )
        marked = (modes * weights).tolist()
        wrong = predictions * arb_mat([[1] * 4, marked[8], marked[9], marked[11]])
        for i in range(4):
            assert wrong[0, i] > arb("1.67")
            assert marked[10][i] - wrong[1, i] > arb("0.082")

    # Independent full-release replay with 37 extra unknown sweeps and rounded waits.
    positions, v, u = f.release()
    v = np.linalg.matrix_power(u, 37) @ v
    fields = np.array([np.isin(positions, side) for side in DISTAL])
    record = np.zeros((4, 4))
    for pr in pmf:
        record += pr * (fields @ abs(v) ** 2)
        v = u @ v
    decoder = np.array(predictions.tolist(), float)
    observed = decoder @ np.vstack([np.ones(4), record[[0, 1, 3]]])
    np.testing.assert_allclose(observed[0], [0, 1, 0, 1], atol=2e-8, rtol=0)
    np.testing.assert_allclose(observed[1], record[2], atol=5e-9, rtol=0)

"""Earliest and minimum-gain positive entropy balances for five-holder end tags."""

import json
from math import log

from flint import arb, arb_mat, ctx
import numpy as np
from sympy import Matrix

from ..row_27 import five_history as h, five_signal as s


DATA = json.loads(h.OUT.read_bytes())
OPS = s.operator(h.STOPS)
FULL = (0, 1, 3, 6, 7)
STATIONARY = (0, 1, 6, 7)


def design(which):
    m = OPS[:, 1:]
    if which == STATIONARY:
        m[:, 0] += m[:, 1]
        m.col_del(1)
    target = -Matrix.eye(m.cols)[:, -2]
    chosen = m[list(which), :]
    v = chosen.T.inv() * target
    return m, chosen, v


def ball(x):
    return arb(int(x.p)) / int(x.q)


def test_shortest_window_and_minimum_gain():
    assert [h.STOPS[i] for i in FULL] == [(4, 6), (4, 10), (4, 14), (0, 19), (4, 22)]
    assert tuple(h.STOPS[:7]) == s.STOPS
    # Along this direction every informative rate moves towards one half before 22.
    z = OPS[:7, :] * Matrix([0, 0, 0, 1, 1, -2])
    with ctx.workprec(192):
        beta = 2 * arb(2).log() / 3
        k = arb(3).sqrt() / 2
        x, y, last = [(-beta * t).exp() for t in (arb(3) / 2 - k, arb(3) / 2 + k, 3)]
        norm = 10 + 8 * (x + y) + last
        p = (4 * (x + y) + last) / norm
        q = 3 * p + 8 * k * (y - x) / norm
        baseline = [1, p, p, p, q, last / norm]
        rates = [
            sum(ball(a) * b for a, b in zip(OPS.row(i), baseline, strict=True))
            for i in range(OPS.rows)
        ]
        slope = [((1 - r) / r).log() for r in rates]
        assert all(ball(t) * slope[i] > 0 for i, t in enumerate(z))
        for which, total in [(FULL, "91.222272"), (STATIONARY, "84.519510")]:
            m, chosen, v = design(which)
            a = arb_mat([[ball(t) for t in chosen.row(i)] for i in range(chosen.rows)])
            dual = a.solve(arb_mat([[1 / slope[i]] for i in which]))
            gains = [beta * ball(u) / slope[i] for u, i in zip(v, which, strict=True)]
            assert min(gains) > 0 and abs(sum(gains) - arb(total)) < arb("1e-6")
            for i in range(m.rows):
                if i not in which:
                    val = sum(ball(t) * dual[j, 0] for j, t in enumerate(m.row(i)))
                    assert slope[i] * val < arb("0.93")


def binary(p):
    return -p * np.log(p) - (1 - p) * np.log1p(-p)


def matches(name):
    return np.array(DATA["records"][name]["matches"])[list(FULL)] / h.UNIT


def test_finite_entropy_and_held_last_match():
    _, _, v = design(FULL)
    coeff = np.array(v, float).ravel()
    assert (20 + abs(coeff[:-1]).sum()) / abs(coeff[-1]) < 6
    beta = 2 * log(2) / 3
    r0 = matches("reference")
    gains = beta * coeff / np.log((1 - r0) / r0)
    np.testing.assert_allclose(
        gains, [16.869072, 49.261852, 0.771645, 2.973134, 21.346569], rtol=0, atol=6e-7
    )
    # Blind half the reported bits. The inputs, delay choices and prices stay fixed.
    noisy = 0.25 + 0.5 * r0
    new = 2 * beta * coeff / np.log((1 - noisy) / noisy)
    assert abs(sum(new) - 368.312668) < 1e-6
    lab = h.five.e.labels("A")
    outcomes = np.repeat(h.e.VALUES, h.e.RANKS)
    p0 = np.exp(-beta * outcomes)
    p0 /= p0.sum()
    for name, rho in h.inputs():
        p = (lab.conj().T @ rho @ lab).diagonal().real
        assert min(p) > 0
        r = matches(name)
        delta = r - r0
        dq = (p - p0) @ outcomes
        predicted = r0[-1] - (dq + delta[:-1] @ coeff[:-1]) / coeff[-1]
        assert abs(predicted - r[-1]) < 6e-12
        lhs = h.e.entropy(p) - h.e.entropy(p0) + gains @ (binary(r) - binary(r0))
        div = r * np.log(r / r0) + (1 - r) * np.log((1 - r) / (1 - r0))
        rhs = -p @ np.log(p / p0) - gains @ div
        assert abs(lhs - rhs) < 1e-10 and rhs < 1e-12
        assert (
            abs(new @ (delta * 0.5 * np.log((1 - noisy) / noisy)) + beta * dq) < 1e-10
        )

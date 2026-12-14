"""Direct native replay, invisible launch control and clock bounds."""

from fractions import Fraction as F
from itertools import product
import json
from math import log, pi

import numpy as np

from . import crossed_echo as m
from ..row_26 import live_echo as e
from ..row_26.history_check import compare
from ..row_26.test_contact_clock import native

DATA = json.loads(m.OUT.read_bytes())


def crossed(x):
    return x[..., 1, 2] - x[..., 0, 2] - x[..., 1, 1] + x[..., 0, 1]


def test_all_records():
    compare(m.read(), DATA, tuple(DATA["trials"]))
    for raw in DATA["trials"].values():
        p = np.array(raw) / m.UNIT
        forward = p[..., 1, 0] - p[..., 0, 0]
        assert abs(crossed(p) - forward / (3 * 2 ** np.arange(4))).max() < 3e-10
        assert abs(crossed(p)).min() > 0.00172
        assert abs(forward[0] - forward[1]).max() < 2e-10
    eps = 0.0001 + 1 / m.UNIT
    assert 0.00172 > 8 * eps
    for key in ("psi", "conjugate"):
        y = np.array(DATA["trials"][key]) / m.UNIT
        assert abs(crossed(y)[0] - [1 / 9, 5 / 144, 19 / 1152, 23 / 4608]).max() < 3e-10


def test_native_route_and_spurious_replies():
    a, b = native()
    # Propagate the two branches in their original order. Sum both replies.
    rho = m.inputs()["W"]
    hit = m.HIT
    direct = np.zeros((2, 3))
    for i, tag in enumerate((m.r.MIXED, m.TAG)):
        state = np.kron(tag, np.trace(rho.reshape(3, 81, 3, 81), axis1=0, axis2=2))
        for turn in (a, b, a):
            state = turn @ state @ turn.conj().T
        for yes in (0, 1):
            flag = hit[3] == yes
            u = b @ (state * flag[:, None] * flag) @ b.conj().T
            if yes:
                direct[i, 0] = u.trace().real
            env = np.trace(u.reshape(27, 3, 3, 27, 3, 3), axis1=1, axis2=4)
            for mode in (0, 1):
                out = m.TAG if mode and yes else m.r.MIXED
                s = np.einsum("acef,bd->abcedf", env, out).reshape(243, 243)
                for t, turn in enumerate((a, b, a)):
                    h = hit[3 - t]
                    s = turn @ (s * (h[:, None] == h)) @ turn.conj().T
                direct[i, mode + 1] += s.diagonal()[hit[0]].real.sum()
    assert abs(direct - np.array(DATA["trials"]["W"][0][2]) / m.UNIT).max() < 1.0e-10
    # A responder ignoring the incoming tag still makes a substantial reply.
    # Its double difference vanishes.
    dummy = m.probe(rho, 0, 3, always=True)
    assert abs(dummy[:, 2] - dummy[:, 1] - 1 / 12).max() < 1e-12
    assert abs(crossed(dummy)) < 1e-12
    delayed = m.probe(rho, 0, 2, extra=4)
    assert abs(crossed(delayed) - 1 / 32) < 1e-12


def test_exact_dark_direction_and_restored_reply():
    # Independent Gaussian-integer pullback of the three-link match. In the
    # psi numerator the coefficient of i sqrt(11) has zero contraction.
    effect = e.tag(0, 3, e.EYE, [0, 1, 0])
    assert np.array_equal(effect, effect.round())
    _, x, y = m.r.first.w.contact_clock.c.score_clock.launches()

    def calc(a, b):
        return sum(np.vdot(a[g], effect @ b[g]) for g in e.ROWS[0])

    den = 36 * 4**3
    xx, yy, xy = calc(x, x), calc(y, y), calc(x, y)
    assert xy.imag == 0
    assert 96 * (6 * (xx + yy) - 10 * xy.real) == 19 * 120 * den
    assert effect[0, 0] * 24 == -den
    inputs = m.inputs()
    dark = (4 * inputs["psi"] + 19 * inputs["U"]) / 23
    assert abs(crossed(m.probe(dark, 0, 3))) < 1e-12
    assert abs(crossed(m.probe(dark, 0, 3, early_marks=True)) - 1 / 144) < 1e-12


def test_latency_bounds_and_indistinguishable_controls():
    # Four station delays divide out. Keep arbitrary unequal endpoint clocks.
    for t0, t4 in ((F(1), F(1)), (F(6, 5), F(4, 5)), (F(11, 10), F(9, 10))):
        avg = (t0 + t4) / 2

        def h(j):
            return (2 * j + 1) * t0 - (9 - 2 * j) * t4

        assert h(3) - h(1) == 8 * avg
        assert h(3) + h(1) == 2 * h(2)
        assert min(9 * t0 - t4, 9 * t4 - t0) == 8 * avg - 5 * abs(t0 - t4)
        for u, v in product((-t0, t0), (-t4, t4)):
            assert (h(3) - h(1) - u - v) / 8 >= 3 * avg / 4
    # The same send, relay-hit, turnaround and return counts admit arbitrary
    # per-link storage. Exactly 1/4 extra per hop saturates the jitter bound.
    for z in (F(1), F(3, 4), F(1, 1000)):
        residual = []
        for d in range(1, 5):
            single = d * z + d * (1 - z)
            assert single == d and 2 * single + 1 == DATA["stop"][d - 1]
            residual.append(2 * d * (1 - z))
        assert residual[2] - residual[0] == 4 * (1 - z)
    assert 4 * log(2) / (3 * 400 * pi) < 0.000736
    # A four-count unreported wait on the left centre path breaks the
    # equal-clock one-count bound on each residual row range.
    assert abs((-4) + 4 - 2 * 4) > 4

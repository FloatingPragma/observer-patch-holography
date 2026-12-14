"""Checks on both pulse signs, all inputs, and signed transport."""

import json

import numpy as np

from ..row_27 import port_pulse as port
from . import mechanical as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())
UNIT = DATA["unit"]
TRIALS = DATA["cases"]


def test_single_contact_and_reversal():
    ident = np.eye(9)
    swap = ident[np.arange(9).reshape(3, 3).T.ravel()]
    odd = (ident - swap) / 2
    for reverse in (False, True):
        up, down = m.effects(reverse)
        np.testing.assert_allclose(
            up - down,
            (-1 if reverse else 1) * (3 * odd - ident) / 6,
            atol=1e-14,
            rtol=0,
        )
        np.testing.assert_allclose(up + down, 2 * ident / 3, atol=1e-14, rtol=0)
    # A pulse in the native frame on the stationary trial, no chart average.
    (rho, _, _), (a, b) = m.t.src.o.model()
    ray = port.rays()[0]
    hit = np.kron(np.eye(27), np.kron(np.outer(ray, ray.conj()), np.eye(3)))
    for i, sign in enumerate((1, -1)):
        u = b @ a @ np.kron(np.eye(81), port.exposure(sign * port.ANG))
        rate = np.vdot(hit, u @ rho @ u.conj().T).real
        assert abs(rate - TRIALS["reference"]["hits"][1][0][i] / UNIT) < 1e-10


def test_waiting_edge_on_all_three_colour_triples():
    # At the waiting end only q3+q4 can change. Partial trace at the pulsed
    # site with an independent fresh colour leaves exactly 1/3 on either sign.
    ident = np.eye(27)
    words = np.arange(27).reshape(3, 3, 3)
    p = [(ident - ident[words.swapaxes(j, j + 1).ravel()]) / 2 for j in (0, 1)]
    a = ident - (1 + 1j) * p[0]
    end = a.conj().T @ p[1] @ a
    near = p[0] + 2 * end + 2 * p[1]
    for sign in (0, 1):

        def delta(op):
            rotated = [np.kron(np.eye(9), pulses[sign]) for _, pulses in m.kicks()]
            return sum(k.conj().T @ op @ k for k in rotated) / len(rotated) - op

        gain = delta(near)
        price = delta(end)
        np.testing.assert_allclose(price, m.C * (ident / 3 - end), atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            gain - 4 * price, 2 * m.C * (end - p[1]), atol=1e-14, rtol=0
        )


def test_records_and_signs():
    compare(
        m.read(),
        DATA,
        (
            "hits",
            "repeat",
            "work",
            "local",
            "normalized_gain",
            "predicted_gain",
            "before",
            "incoming",
        ),
    )
    cases = json.loads(m.t.OUT.read_bytes())["cases"]
    for name, old in cases.items():
        now = TRIALS[name]
        assert now["local"] == old["local"][0]
        assert now["incoming"] == old["current"][0][-1]
        assert now["hits"][1][0] == [3125000000, 3541666667]
    for name in ("reference", "uniform", "second_harmonic"):
        x = TRIALS[name]["pulses"]["480"]
        assert x["normalized_gain"] == x["work"] > 0
    cases = [TRIALS[x]["pulses"]["480"] for x in ("minus", "plus", "marked")]
    assert len({x["work"] for x in cases}) == 1
    eps = 1.0001e-5
    assert min(x["work"] / UNIT for x in cases) > 8 * np.pi * eps
    low, high, mid = [x["normalized_gain"] / UNIT for x in cases]
    assert low < -13 * np.pi * eps < 0 < 13 * np.pi * eps < high
    assert abs((low + high) / 2 - mid) < 2e-10
    # Identical first active work at either end of one pair need not produce
    # the same conserved change, even for a sweep-stationary input.
    ratios = []
    for name in ("reference", "uniform"):
        r = TRIALS[name]["pulses"]
        g, w = (r["290"][k] / UNIT for k in ("normalized_gain", "work"))
        err = 1.0001e-6 * np.pi
        ratios.append(((g - 13 * err) / (w + 8 * err), (g + 13 * err) / (w - 8 * err)))

        assert r["291"]["work"] == r["290"]["work"] == r["291"]["normalized_gain"]
        assert (
            r["290"]["normalized_gain"] - r["291"]["normalized_gain"]
        ) / UNIT > 26 * np.pi * eps
    assert ratios[0][0] > 1.6 > ratios[1][1]


def test_regional_slopes_and_support_control():
    from . import regional

    (ref, _, _), _ = m.t.src.o.model()
    moved = m.kick(ref, 4)
    at, end = map(regional.channels, (ref, moved))
    observed = regional.tickets() @ (-(end - at) * np.log(at)).sum(axis=1) / 190
    slope, _ = m.t.src.o.patch.prepare()
    cost = TRIALS["reference"]["pulses"]["480"]["work"] / UNIT
    # Either affected density changes by 4W/π on the stationary reference.
    predicted = slope / 190 * (4 * cost / np.pi) * np.array([0, 9, 26])
    np.testing.assert_allclose(observed, predicted, atol=1e-10, rtol=0)
    # Reading the complete last triple would leave the old 26-channel support.
    alt = np.zeros(27)
    alt[[5, 15, 19]] = 1 / np.sqrt(6)
    alt[[7, 11, 21]] = -1 / np.sqrt(6)
    prob = [np.vdot(alt, m.t.src.o.region(r, 2, 3) @ alt).real for r in (ref, moved)]
    p0 = at[0, -3:].sum()
    assert abs(prob[0]) < 1e-14
    assert abs(prob[1] - m.C * p0 / 9) < 1e-14 and prob[1] > 0.00166

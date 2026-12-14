from fractions import Fraction as F
import json

import numpy as np

from ..row_26.history_check import compare
from . import hidden_signal as trial

m = trial.m
DATA = json.loads(trial.OUT.read_bytes())


def test_certificate_and_replay():
    compare(trial.read(), DATA, ("rates",))
    assert DATA["blind_checks"] == 100
    assert 2 * 243**2 * 4 * 2520 * 27852 * 4**4 < 2**53
    a, b, c, d = DATA["plus_minus_contrast"]
    assert a == b == ["0", "0"]
    assert c == ["-741/2000000", "741/2000000"]
    assert d == ["309/4000000", "-151/800000"]
    v = np.array(DATA["rates"]) / trial.UNIT
    diff = v[:, 0] - v[:, 1]
    np.testing.assert_allclose(diff[1], (diff[0] + diff[2]) / 2, rtol=0, atol=2e-10)
    np.testing.assert_allclose(
        diff[2] - diff[0],
        np.array([[float(F(s)) for s in row] for row in (a, b, c, d)]),
        rtol=0,
        atol=2e-10,
    )


def test_no_gain_and_random_delay():
    # Allow separate errors on every raw frequency, including at first arrival.
    rows = DATA["rates"]
    x, y = [
        [F(r[0][n][0] - r[1][n][0], trial.UNIT) for n in range(1, 4)]
        for r in (rows[0], rows[2])
    ]
    e = F("0.000020001")
    assert max(*x[:2], *y[:2]) < -e < e < min(x[2], y[2])
    # Minus to plus at four. Every lagged contribution is nonpositive.
    assert (y[0] - e) / (x[0] + e) * (x[2] + e) < y[2] - e
    # Plus to minus at three. Compare magnitudes of negative contributions.
    assert (x[0] + e) / (y[0] - e) * (y[1] + e) < x[1] - e


def test_rotated_ray_and_unread_pulse():
    # Coherent phase and an unread which-answer comparison in another chart.
    states, _ = trial.h.distributions()
    ray = list(m.v.settings())[-1]
    p = np.kron(ray, m.EYE)
    ident = np.eye(243)
    effects = []
    for j in (2, 3):
        ids = np.argsort(m.ROWS[j].ravel())
        effects.append(p[np.ix_(ids, ids)])
    for state, expected in zip(states, DATA["rates"], strict=True):
        for case, mark in enumerate((False, True)):
            rates = []
            for sign in [1, -1]:
                pulse = ident + (sign * 1j - 1) * p
                rho = pulse @ state @ pulse.conj().T
                if mark:
                    rho = p @ rho @ p + (ident - p) @ rho @ (ident - p)
                result = []
                for n in range(4):
                    for k in (n % 2, 2 + n % 2):
                        swap = m.SWAPS[k]
                        rho = rho + 1j * rho[swap]
                        rho = (rho - 1j * rho[:, swap]) / 2
                    result.append([np.vdot(z, rho).real for z in effects])
                rates.append(result)
            if case:
                np.testing.assert_allclose(rates[0], rates[1], atol=1e-13, rtol=0)
            else:
                np.testing.assert_allclose(
                    rates, np.array(expected) / trial.UNIT, atol=1e-10, rtol=0
                )

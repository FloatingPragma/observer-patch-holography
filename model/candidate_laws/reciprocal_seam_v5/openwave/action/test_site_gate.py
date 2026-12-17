"""Check the first signed phase response and a universal charge-linear alias."""

import json
from itertools import product
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm

from . import site_gate as m


def test_port_registration_and_first_comparison():
    actual = m.report()
    saved = json.loads(m.OUT.read_bytes())
    assert saved["manifest"] == actual["manifest"]
    for k in ("line_suffix", "depths"):
        assert list(actual[k]) == saved[k]
    for e in (1, 2):
        v, old = actual[f"E_{e}"], saved[f"E_{e}"]
        for arm, rates in v["rates"].items():
            np.testing.assert_allclose(rates, old["rates"][arm], rtol=0, atol=1e-12)
            np.testing.assert_allclose(
                m.ratios(rates), (3 - 2 * e) / (18 * pi), rtol=0, atol=1e-13
            )
        for key, value in v["inverse"].items():
            np.testing.assert_allclose(old["inverse"][key], value, rtol=0, atol=1e-12)
        assert abs(v["inverse"]["entry"]) < 1e-13
        assert abs(v["inverse"]["mode_spread_signed"]) < 1e-13
        assert (
            abs(v["inverse"]["held_middle_line"] - v["inverse"]["middle_line"]) < 1e-13
        )
    assert abs(saved["unread_line"] - actual["unread_line"]) < 1e-13
    assert abs(actual["unread_line"] - 0.5) < 1e-13


def counterrates(size, x, full_cancellation):
    # Change the price on every internal link. Compare two rules for the
    # same per-charge potential on the holders that can still exchange.
    d = np.diff(np.eye(size), axis=0)
    k = np.eye(size - 1) / (27 * pi) + 0.01 * d @ d.T
    prices = []
    for pair in ((0, -3), (-3, 0)):
        q = np.array((*pair, -3, 0)[:size])
        n = np.array(m.banks(1, x)[:size])
        net = np.array((1, 2)) if size == 2 else n
        field = np.cumsum(net + q)[:-1]
        potential = -0.02 * (net if full_cancellation else n)
        prices.append(field @ k @ field + potential @ q)
    gate = expm(-1j * (pi / 4) * (np.diag(prices) + np.array([[1, -1], [-1, 1]])))
    a, b = gate[1]
    return [abs(a) ** 2, abs(a - b) ** 2 / 2]


def test_both_prices_on_the_same_detector():
    nominal = json.loads(m.OUT.read_bytes())["E_1"]["rates"]
    for hidden in (False, True):
        rates = {
            key: [counterrates(size, x, hidden) for x in m.MOVES]
            for key, size in (("pair", 2), ("line", 4))
        }
        info = m.infer(rates)
        np.testing.assert_allclose(rates["line"], nominal["line"], rtol=0, atol=1e-13)
        if hidden:
            np.testing.assert_allclose(
                rates["pair"], nominal["pair"], rtol=0, atol=1e-13
            )
            assert abs(info["entry"]) < 1e-13
        else:
            assert abs(info["mode_spread_signed"] - 0.02 * sqrt(2)) < 1e-13
            assert rates["pair"][0][1] > 0.5238
            assert rates["pair"][2][1] < 0.4939
        assert abs(info["middle_line"] - info["held_middle_line"]) < 1e-13


def test_any_new_charge_can_be_hidden_by_a_linear_site_price():
    # All allowed release labels, including vacancies and all three positive colours.
    q = np.array(list(product(m.law.Q[:6], repeat=4)))
    d = np.diff(np.eye(4, dtype=int), axis=0)
    for e, x in product((1, 2), m.MOVES):
        n = np.tile(m.banks(e, x), (len(q), 1))
        # Close the remote end for each inventory. n stays fixed under all swaps.
        n[:, -1] -= (n + q).sum(axis=1)
        field = np.cumsum(q + n, axis=1)[:, :-1]
        shift = ((field @ d) ** 2 - 2 * n * q).sum(axis=1)
        np.testing.assert_array_equal(shift, (q**2 + n**2).sum(axis=1))


def test_spectral_identity_and_bounds():
    d = np.diff(np.eye(4), axis=0)
    vals, vec = np.linalg.eigh(d @ d.T)
    for f in np.eye(3):
        k = vec @ np.diag(f) @ vec.T
        assert abs(f[2] - f[0] + 2 * sqrt(2) * k[0, 1]) < 1e-13
    np.testing.assert_allclose(vals, 2 + sqrt(2) * np.arange(-1, 2))
    dt = (1 + 0.01769) * 1e-7 / (0.49996 - 1e-7)
    dk = 4 * dt / 6
    assert dt < 2.1e-7 and dk < 1.4e-7
    assert dk * 2 * sqrt(2) < 4e-7 and dk + 4 * 4.7e-8 < 3.3e-7

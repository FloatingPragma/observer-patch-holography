"""Independent one-contact calculation and exact charge-only error certificate."""

from fractions import Fraction
from itertools import product
import json
from math import hypot, pi, sin

import numpy as np
import pytest

from . import shared as s


RAW = json.loads(s.OUT.read_bytes())
REF = json.loads(s.screening.OUT.read_bytes())
U = RAW["unit"]
P1, P2 = [r[0] for r in REF["each"]["low"][1:]]


def test_replay_and_stationary_price():
    assert s.run() == RAW
    assert U == REF["unit"] == 10**12
    g, x = pi / 4, 1 / 108
    w = hypot(g, x / 2)

    def p(n):
        return (g * sin(n * w) / w) ** 2

    for source, sign in (("low", 1), ("high", -1)):
        bank = RAW["each"][source]
        for mode in ("free", "marked"):
            for n, (q, square, odd) in enumerate(bank[mode], 1):
                rate = p(n) if mode == "free" else p(1) + (1 - 2 * p(1)) * p(n - 1)
                expected = rate if sign > 0 else 1 - rate
                assert abs(q / U - expected) < 5.1e-13
                assert square == q
                price = (x * square + 2 * g * odd) / U
                base = g + x * (sign < 0)
                shift = sign * x * p(1) if mode == "marked" else 0
                assert abs(price - base - shift) < 9e-13
        assert bank["free"][0][:2] == bank["marked"][0][:2]
        assert abs(s.infer(bank, P1 / U, P2 / U) - sign * p(1)) < 3e-8


def test_only_stock_gives_signed_price_and_predicts_count_four():
    for source, sign in (("low", 1), ("high", -1)):
        bank = RAW["each"][source]
        delta = [a[0] - b[0] for a, b in zip(bank["marked"], bank["free"], strict=True)]
        c = Fraction(P2, 2 * P1) - 1
        predicted = delta[0] + (1 + 2 * c) * (delta[2] - delta[1])
        assert abs(predicted - delta[3]) < 5
        # Enlarge the calibration box: p1 in the denominator may vary independently
        # of its occurrence in c. Check each endpoint by linear fractional monotonicity.
        for a, b, d, e, f, h in product((-(10**6), 10**6), repeat=6):
            c = Fraction(P2 + a, 2 * (P1 + b)) - 1
            den = 2 * (U * (1 - c) - 2 * (P1 + d))
            assert den > 0
            value = (
                delta[0] + 2 * e - 2 * c * (delta[1] + 2 * f) + delta[2] + 2 * h
            ) / den
            assert Fraction(349, 1000) < sign * value < Fraction(702, 1000)


def test_two_stops_do_not_weigh_unknown_coherences():
    # Antipodal pure inputs with the same two charge readings and different work.
    g, x = pi / 4, 1 / 108
    a, b = RAW["contacts"][0]
    arm = s.d.Sector([(a, b)], {a: 1, b: 0}, [0])
    u = np.column_stack([arm.evolve(1, v) for v in np.eye(2)])
    phase = 1j * np.conj(np.conj(u[1, 0]) * u[1, 1])
    phase /= abs(phase)
    v = [np.array([1, t * phase]) / np.sqrt(2) for t in (-1, 1)]
    for n in (0, 1):
        q = [abs(arm.evolve(n, y)[1]) ** 2 for y in v]
        assert abs(q[0] - q[1]) < 1e-14
    prices = [x * abs(y[1]) ** 2 + g * abs(y[0] - y[1]) ** 2 for y in v]
    assert abs(prices[0] - prices[1]) > 1.57


def test_neutral_moving_control_has_zero_work_shift():
    bank = RAW["neutral_first_low"]
    assert bank["free"][1][0] - bank["marked"][1][0] == U // 2
    for records in bank.values():
        assert all(row[1:] == [0, U // 2] for row in records)
    with pytest.raises(ValueError, match="calibration"):
        s.infer(bank, 0.5, 1)


def test_same_full_rank_reference_changes_price_at_fixed_shares():
    a, b = RAW["contacts"][0]
    sector = s.d.Sector([(a, b)], {a: 1, b: 0}, [0])
    unitary = np.column_stack([sector.evolve(1, v) for v in np.eye(2)])
    p = P1 / U
    for t in (-1, -0.5, 0, 0.5, 1):
        rho = np.zeros((2, 2), complex)
        measured = np.zeros(3)
        for index, name in enumerate(("low", "high")):
            sign = 1 - 2 * index
            free = np.outer(unitary[:, index], unitary[:, index].conj())
            for marked, mode in enumerate(("free", "marked")):
                weight = (1 + sign * t * (2 * marked - 1)) / 4
                rho += weight * (np.diag(np.diag(free)) if marked else free)
                measured += weight * np.array(RAW["each"][name][mode][0]) / U
        np.testing.assert_allclose(measured[:2], 0.5, atol=1e-14, rtol=0)
        target = 0.5 + np.array([-1, 1]) * abs(t) * np.sqrt(p * (1 - p)) / 2
        np.testing.assert_allclose(np.linalg.eigvalsh(rho), target, atol=1e-14, rtol=0)
        expected = pi / 4 + 1 / 216 + t * p / 216
        assert abs(np.trace(rho @ sector.hamiltonian) - expected) < 3e-15
        assert abs(measured[1] / 108 + pi / 2 * measured[2] - expected) < 1e-12

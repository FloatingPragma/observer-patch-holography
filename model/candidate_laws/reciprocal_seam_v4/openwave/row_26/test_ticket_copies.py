"""The outer survey and independent copies of the same conditional comparison."""

from fractions import Fraction as F
import json
from math import log

import numpy as np

from . import contact_tensor as t
from .test_contact_clock import native, observed


def test_sharp_parts_and_counting_bounds():
    # Use each actual time reader, before any pulling back through a turn.
    eye = np.eye(9)
    for table in t.c.effects()[0, :, 0]:
        leader = table.sum(axis=1)
        for p, (both, changed, same) in zip(leader, table, strict=True):
            for proj, rank in ((p, 3), (both, 1), (2 * changed, 2)):
                assert abs(proj @ proj - proj).max() < 1e-14
                assert abs(proj.trace() - rank) < 1e-14
            assert abs(p @ both - both).max() < 1e-14
            assert abs(changed - same).max() < 1e-14
        assert abs(leader.sum(axis=0) - eye).max() < 1e-14
    assert 3**5 == 243 < 2 * 3**5  # a rank-one leader cell cannot give 1/3
    assert 6**2 > 243 // 9  # all other sharp answers inside one agreement

    # Every slot of the held odd mixture gives the same response, at
    # every basis. No assumption that the pooled observations factor.
    ref, high, _, _ = t.j.prepare()
    rows = []
    for rho in (ref, high):
        full = t.c.probabilities(t.pairs(rho), t.c.effects())[:, 0, :, 0]
        rows.append(np.stack([full[..., 1], full[..., 0] + full[..., 2]], axis=-1))
    assert abs(rows[0] - [1 / 9, 2 / 9]).max() < 1e-14
    gain = -((rows[1] - rows[0]) * np.log(rows[0])).sum(axis=(-2, -1))
    assert gain.shape == (8, 4)
    assert abs(gain - log(2) / 60).max() < 1e-14


def test_region_and_cost():
    rest = F(190, 600)
    boosted = F(1345, 2400)
    for v, weight in ((0, rest), (0.6, boosted), (-0.6, boosted)):
        assert abs(t.sb.tickets(v)[2].sum() / t.SCALE - weight) < 1e-14
    assert 4 / rest < F("12.632") and 2 / rest < F("6.316")
    assert 4 / boosted < F("7.138") and 2 / boosted < F("3.569")
    # Blank bound and the lower cost at z=3/4. Use pi>3.1415926,
    # ln(2)<.69314719 in the comparison.
    a = F(354, 640)
    w = a / 2 * (1 - F(4, 9))
    assert w == F(59, 384)
    lower = F(3, 4) * w * 40 * F("3.1415926") / F(".69314719")
    assert lower > F("20.8913") > 5 / rest
    cost = json.loads(t.OUT.with_name("return_cost.json").read_bytes())
    assert cost["share"] == [354, 1280]
    assert cost["two_counts"]["multiplier_at_three_quarters"] / cost["unit"] > lower
    assert (1 - (F(1, 3) + F(".01")) / a) / 12 > F(".0316")


def test_two_disjoint_native_readings_and_same_marginal_control():
    gate = native()[0]
    ref, high, _, _ = t.j.prepare()

    def replies(rho, leaders):
        table = observed(rho, gate, leaders)
        return t.j.split(table).sum(axis=-1).reshape(6, 6)

    expected = np.tile([2 / 9, 1 / 9], 3)
    joint = np.outer(expected, expected)
    for leaders in ((1, 3), (0, 2)):
        data = replies(ref, leaders)
        for axis in (0, 1):
            assert abs(data.sum(axis=axis) - expected).max() < 1e-14
        delta = replies(high, leaders) - data
        if leaders == (1, 3):
            assert abs(data - joint).max() < 1e-14
            assert abs((delta * np.log(data)).sum() + log(2) / 30) < 1e-14
        else:
            assert abs(data[1, 1] - 1 / 81) > 0.00069
            assert abs((delta * np.log(data / joint)).sum()) > 1e-5


def test_repeated_half_exchange_and_calibrated_side_bits():
    # Retain the ORIGINAL leader colour. Each measurement projects onto
    # both / partner only / leader only, before the next isolated visit.
    turn = np.eye(9) - (1 + 1j) * t.c.ODD
    eye = np.eye(3)
    for ray in t.c.m.settings():
        both = np.kron(ray, ray)
        sides = [np.kron(eye - ray, ray), np.kron(ray, eye - ray)]
        for previous in sides:
            for after in sides:
                k = after @ turn @ previous
                assert abs(k.conj().T @ k - previous / 2).max() < 1e-14
        assert abs(turn @ both - both).max() < 1e-14
        # One more directed trial checks the coarse/full classification.
        initial = np.kron(ray, eye)
        for idx, first in enumerate([both, *sides]):
            for jdx, second in enumerate([both, *sides]):
                k = second @ turn @ first @ turn @ initial
                expected = both if idx == jdx == 0 else sides[1] * bool(idx * jdx) / 4
                assert abs(k.conj().T @ k - expected).max() < 1e-14


def test_same_marginals_and_failure_of_full_stationarity():
    # A single x. All three blocks have equal probability 1/3 at both ends.
    # The held odd pair raises mismatch probability by 1/30 per admixture.
    factors = []
    for n in (1, 11, 12):
        count = 2**n
        full = np.append([1 / 3], np.full(count, 2 / (3 * count)))
        change = np.append([-1.0], np.full(count, 1 / count)) / 30
        for j in range(n):
            hit = np.arange(count) >> j & 1
            assert abs(full[1:] @ hit - 1 / 3) < 1e-13
            assert abs(change[1:] @ hit - 1 / 60) < 1e-13
        assert abs(-change @ np.log(full) - (n - 1) * log(2) / 30) < 1e-13
        # Only the all-zero mismatch word merges with agreement.
        short = np.append([full[:2].sum()], full[2:])
        delta = np.append([change[:2].sum()], change[2:])
        factors.append(-(delta @ np.log(short)) * 60 / log(2))
    assert abs(factors[0] - 1) < 1e-13
    target = json.loads(t.OUT.with_name("return_cost.json").read_bytes())
    need = target["two_counts"]["multiplier_at_three_quarters"] / target["unit"]
    chance = (need - factors[1]) / (factors[2] - factors[1])
    assert abs(factors[1] - 19.99304939) < 1e-8
    assert abs(factors[2] - 21.99603710) < 1e-8
    assert 0.44847 < chance < 0.44849

    # Identical or complementary signs have the same one-time marginals.
    # Both have stationary full entropy. Only identical signs give a slope.
    for merge, rate in ((True, log(2) / 60), (False, 0)):
        weights = np.array([2, 1]) if merge else np.ones(3)
        slope = np.array([-1, 1]) if merge else np.array([-2, 1, 1])
        assert abs(-slope @ np.log(weights / 3) / 60 - rate) < 1e-14

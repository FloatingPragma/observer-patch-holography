"""Exact compression, calibration and strict conditional-loss controls."""

import json
from fractions import Fraction as Q
from math import isclose, log

import numpy as np

from . import local_ceiling as c


def test_aligned_joint_projectors():
    # Compare full effects, not just the two sweeps used for probabilities.
    w = c.n.basis()[0]
    for end in c.n.REGIONS:
        ops = c.effects(end)
        assert len(ops) == 13
        assert np.array_equal(sum(ops.values()), 6 * (w.T @ w))
        for (k, j, x), op in ops.items():
            assert abs(2 * x - k) <= j
            for y in range((k - j) // 2, (k + j) // 2 + 1):
                assert np.array_equal(op, ops[k, j, y])


def test_gain_and_held_sine():
    # Independent switch/price calibration and swap sum from singlet_modes.
    reg = json.loads(c.n.OUT.read_text())
    for end, dsigma in zip(c.n.REGIONS, (Q(1, 8), Q(17, 84)), strict=True):
        p = c.probabilities(end)
        assert tuple(map(sum, zip(*p.values(), strict=True))) == (1, 0, 0)
        multiplicities = {
            (0, 0): 1,
            (1, 1): 3,
            (2, 2): 3,
            (2, 0): 3,
            (3, 3): 1,
            (3, 1): 2,
        }
        for (k, j, _), (base, cosine, sine) in p.items():
            assert base == Q(multiplicities[k, j], 27)
            assert base > (abs(cosine) + abs(sine)) / 12
        report = c.report(end)
        dw = Q(reg["regions"][end]["switch_slope"])
        z = 0.3 * log(3) * dw
        assert isclose(report["cosine"]["shared"], z, abs_tol=1e-12)
        assert isclose(c.GAIN * report["cosine"]["count_only"], z, abs_tol=4e-12)
        zs = dsigma * (log(2) + 0.3 * log(3)) / 6
        assert isclose(report["sine"]["shared"], zs, abs_tol=1e-12)
        assert report["sine"]["calibrated_count_minus_shared"] > 0.0269


def test_lost_exterior_cannot_saturate_affine_budget():
    # Entropy gap from just k=3,2j=1 and exterior name zero.
    for end, bound in zip(c.n.REGIONS, (Q(125, 10**9), Q(788, 10**9)), strict=True):
        lo, mid, hi = c.binary_trials(end, c.probabilities(end))
        for d in (lo, mid, hi):
            assert min(d.values()) >= 0 and sum(d.values()) == 1
        assert all(lo[key] + hi[key] == 2 * p for key, p in mid.items())

        def mass(d):
            return d[3, 1, 1, True] + d[3, 1, 2, True]

        def prob(d):
            return d[3, 1, 1, True] / mass(d)

        lb = sum(mass(d) * (prob(d) - prob(mid)) ** 2 for d in (lo, hi))
        assert lb > bound
        a, b, e = map(c.conditional_loss, (lo, mid, hi))
        assert b - (a + e) / 2 > float(lb)


def test_receipt():
    actual = c.receipt()
    stored = json.loads(c.OUT.read_text())
    for end in c.n.REGIONS:
        a, b = (s["regions"][end] for s in (actual, stored))
        assert a.pop("per_x_base_cos_sin") == b.pop("per_x_base_cos_sin")
        for name in ("blank", "cosine", "sine"):
            aa, bb = a.pop(name), b.pop(name)
            assert aa.keys() == bb.keys()
            assert all(isclose(aa[k], bb[k], abs_tol=2e-12) for k in aa)
        name = "outer_bit_blank_slack_at_least"
        assert isclose(a.pop(name), b.pop(name), abs_tol=1e-14)
    key = "gain_for_count_only_deviations"
    assert isclose(actual.pop(key), stored.pop(key), abs_tol=2e-12)
    assert actual == stored

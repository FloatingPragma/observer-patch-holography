"""Check both independent reports and bound a calibrated binary substitute."""

from fractions import Fraction as Q
from itertools import product
from math import log
import json

import numpy as np
from ...runner import check
from . import common_area as a


def test_full_support_and_two_separate_measurements():
    check(a.report(), json.loads(a.OUT.read_bytes()))
    n = a.n
    w, words, *_ = n.basis()
    gram = w.T @ w
    (blank, _), _, den = n.preparation()
    for end in n.REGIONS:
        projectors = a.sectors(end)
        assert np.array_equal(sum(projectors), 18 * n.EYE)
        for i, p in enumerate(projectors):
            assert np.array_equal(p @ p, 18 * p)
            assert np.array_equal(gram @ p, p.T @ gram)
            assert int(p.trace()) == 18 * [5, 32, 5][i]
            assert int((blank * p.T).sum()) * 27 == [10, 16, 1][i] * 42 * den * 18
            for q in projectors[:i]:
                assert not np.any(p @ q)
        # Omitting one exterior holder is detectable on the singlet.
        rest = [x for x in n.LABELS if x not in end]
        assert np.any(a.swap_sum(end) - a.swap_sum(rest[:-1]))
        inside = words[:, [n.LABELS.index(x) for x in end]]
        outside = words[:, [n.LABELS.index(x) for x in rest]]

        def totals(group):
            return np.stack([(group == k).sum(axis=1) for k in range(3)], axis=1)

        assert np.all(totals(inside) + totals(outside) == 3)
        types = np.max(totals(inside), axis=1)
        # Columns are the sectors. Rows are all equal, two equal, all different.
        pattern60 = np.array([[18, 0, 0], [36, 45, 0], [6, 15, 60]])
        for i in range(3):
            lhs = 60 * 18 * w[types == 3 - i].T @ w[types == 3 - i]
            rhs = gram @ sum(
                p * k for p, k in zip(projectors, pattern60[i], strict=True)
            )
            np.testing.assert_array_equal(lhs, rhs)
        np.testing.assert_allclose(
            a.PATTERNS @ (pattern60 / 60), a.SCORES, atol=1e-14, rtol=0
        )


def test_conditional_means_and_precision():
    d = a.report()
    x, y = np.log([2, 3])
    np.testing.assert_allclose(a.UNIT_SLOPES @ a.SCORES, [x, y], rtol=0, atol=2e-15)
    assert abs(d["sector_blank"]["mean"] - d["pattern_blank"]["mean"]) < 1e-14
    assert 0.04229 < d["sector_blank"]["variance"] < 0.04230
    assert 0.2094 < d["pattern_blank"]["variance"] < 0.2095
    assert abs((a.UNIT_SLOPES @ np.array([3, 0, -3]))[1]) < 1e-14


def test_binary_floor_exact_with_rational_log_intervals():
    # ln(n)=2 atanh((n-1)/(n+1)), with a geometric bound on the remainder.
    def enclosure(n):
        z = Q(n - 1, n + 1)
        lo = sum(2 * z**k / k for k in range(1, 65, 2))
        return lo, lo + 2 * z**65 / (65 * (1 - z * z))

    (a0, a1), (b0, b1) = map(enclosure, (2, 3))
    threshold = (5 * a1 - 3 * b0) / 8
    optimal = []
    for ranks in product(range(11), range(9), range(2)):
        x, y = a.binary(*ranks)
        if not (x or y):
            assert b0 > threshold
            continue
        if 3 * y == 5 * x:
            optimal.append(list(ranks))
            continue
        values = [
            (y * s - x * t) / (abs(x) + abs(y)) for s, t in product((a0, a1), (b0, b1))
        ]
        assert min(values) > threshold or max(values) < -threshold
    assert optimal == a.report()["binary"]["optimal_ranks"]
    assert optimal == [[0, 2, 1], [5, 3, 0], [5, 5, 1], [10, 6, 0]]
    assert abs(a.report()["binary"]["per_drive"] - log(32 / 27) / 48000) < 1e-18
    for ranks in optimal:
        x, y = a.binary(*ranks)
        gain = log(6) / float(x + y)
        assert max(abs(gain * x - log(2)), abs(gain * y - log(3))) < 0.021238


def test_conditional_score_error_at_the_uniform_cut():
    # Two inside copies of the mixed irrep, sixteen independent outside labels.
    # A common midpoint on the outside saturates the elementary triangle bound.
    low, high = -0.5, 1.5
    for outside in (np.full(16, 0.5), np.arange(16) / 4 - 1):
        d = sum(abs(outside - low) + abs(outside - high))
        assert d >= 16 * abs(high - low)
    amax = max(a.u.axes()["one_norms"])
    assert 252 * 2 * amax / 42 < Q(66, 100)
    assert max(np.abs(a.UNIT_SLOPES[:, :2]).sum(axis=1)) <= 20 / 3
    assert 0.66 * 1e-5 + 20 * 0.01 / 18000 < 1.8e-5


def test_binary_agreement_bound_for_general_effects():
    rng = np.random.default_rng(716)
    for d in (10, 8, 1):
        a0 = rng.uniform(0, 1, size=d)
        unitary = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))[
            0
        ]
        b = (unitary * rng.uniform(0, 1, size=d)) @ unitary.conj().T
        miss = (
            np.trace(np.diag(a0) @ (np.eye(d) - b.T) + np.diag(1 - a0) @ b.T).real / d
        )
        assert miss >= np.minimum(a0, 1 - a0).mean() - 1e-14
        assert abs(a0.mean() - round(a0.sum()) / d) <= miss + 1e-14
    assert all(252 * 2 * v / 42 < Q(66, 100) for v in a.u.axes()["one_norms"])

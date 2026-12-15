"""Exact tangent coefficients of product launches and conditional local filters."""

from itertools import product
import json

import numpy as np
import pytest

from . import early_weight as w


def adaptive_effect(k, q):
    # Project in the phase-aligned basis. Flip only after the first click.
    hit, miss = np.sqrt(q), np.sqrt(1 - q)
    effect = np.zeros((2**k, 2**k))
    for path in product((0, 1), repeat=k):
        if sum(path) != 2:
            continue
        v = np.ones(1)
        sign = 1
        for y in path:
            v = np.kron(v, [hit, sign * miss] if y else [miss, -sign * hit])
            if y:
                sign = -1
        effect += np.outer(v, v)
    return effect


def test_common_detectors_and_both_extrema():
    b, e, r = w.arms()
    for k, p in ((3, 0.01), (5, 0.0001)):
        levels = np.array([i.bit_count() for i in range(2**k)])
        z, one, two = [(levels == i).astype(float) for i in range(3)]
        g = w.gain(k, p)
        q, a = w.sequential(k, p)
        v = np.sqrt(p) * z - np.sqrt((1 - p) / sum(two)) * two
        y = np.sqrt(p) * z + np.sqrt((1 - p) / sum(two)) * two
        upper = np.outer(y, y) + np.diag(one)

        def slope(effect, j, orthogonal=0.0):
            # Columns of the narrow-subspace launch at orders 1, sqrt(t), t,
            # before normalization. Other outcomes get one common payoff.
            x = b[j] * (r if j == 0 else 1) / k
            change = x * (np.outer(one, one) + np.outer(z, two) + np.outer(two, z)) - b[
                j
            ] * np.outer(z, z)
            assert abs(effect[0, 0] - p) < 1e-14
            return np.sum(change * effect) - np.trace(change) * orthogonal

        assert slope(upper, 1) == pytest.approx(b[1] * (1 - p + p * g), abs=2e-14)
        for effect, amp in (
            (np.outer(v, v), 1 + g),
            (adaptive_effect(k, q), a),
            (p * np.outer(z, z), 1),
        ):
            coin = w.extra(p, amp, b, e, r)
            assert 0 < coin < 1
            narrow = slope(effect, 1, coin)
            assert abs(narrow + p * b[1] * amp) < 2e-14
            assert abs(slope(effect, 0, coin) - narrow * e[0] / e[1]) < 2e-14


def test_receipt_and_control():
    got = w.report()
    old = json.loads(w.OUT.read_bytes())
    for row, saved in zip(got.pop("filters"), old.pop("filters"), strict=True):
        assert row == pytest.approx(saved, rel=2e-10, abs=1e-14)
        assert 0.92 < row["attained_fraction"] < 1
    for name, v in old.items():
        if name == "scope":
            assert got[name] == v
        else:
            np.testing.assert_allclose(got[name], v, rtol=3e-10, atol=1e-13)
    assert abs(w.limiting_norm(128) - got["limiting_norm"]) < 1e-10
    assert got["required_ratio"] > 1.99 and got["count_ratio"] < 1
    # The same sampled pulse up to translation on the two clock grids.
    wide, narrow = w.s.p.WIDTHS
    a = w.s.shape(wide, w.N // 2)[1]
    c = w.s.shape(narrow, w.N)[1]
    np.testing.assert_allclose(a, c, rtol=0, atol=1e-15)

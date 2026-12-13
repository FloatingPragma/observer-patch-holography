"""The determinant and the physical charge cost are independent checks."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import json

import numpy as np
import pytest

from . import star_bound as t
from ...charts import pulse


def test_minimum_and_sharp_witnesses():
    report = t.run()
    assert report["reports_checked"] == 24
    assert json.loads(Path(t.__file__).with_suffix(".json").read_bytes()) == json.loads(
        json.dumps(report)
    )
    assert all(not t.count_changes(n) for n in (1, 2, 3))
    assert t.count_changes(4) == [((0, 0, 0), (3, 1, 1))]
    lo, hi = report["at_zero_star_correction"]
    assert F(lo["lower_minus_upper"]) == -F(1, 3)
    assert F(hi["lower_minus_upper"]) == F(1, 18)
    assert all(F(x) < 0 for x in lo["nine_differences"])
    assert all(F(x) > 0 for x in hi["nine_differences"])
    for p in (lo, hi):
        assert p["total_correction"] == "0"
    assert report["needed_hole_price_above"] == pytest.approx(0.16058178272)


def test_wedge_and_missing_weak_index():
    # Epsilon on the leaves. Removing one index leaves the weak dual
    # (-C1 C2 C3 L, C1 C2 C3 U), in column order.
    eps = np.zeros((3, 3, 3))
    for triplet in permutations(range(3)):
        eps[triplet] = round(np.linalg.det(np.eye(3)[list(triplet)]))
    hole = np.array([[0, 1], [-1, 0]])
    for k in range(12):
        turn = pulse(k, np.pi / 6)
        c, w = turn[:3, :3], turn[3:, 3:]

        def rotate(legs):
            return np.linalg.det(w) * np.einsum("ai,bj,ck,ijk->abc", c, c, c, legs)

        np.testing.assert_allclose(rotate(eps), eps, rtol=0, atol=2e-12)
        np.testing.assert_allclose(
            np.linalg.det(c) * w @ hole, hole @ w.conj(), rtol=0, atol=2e-12
        )
        assert np.linalg.norm(rotate(abs(eps)) - abs(eps)) > 0.01


def test_projected_star_and_every_subregion():
    # Three spokes and a separate grounded edge at each open boundary.
    # The observed leaves have degrees 2, 2, 3.
    d = np.array(
        [
            [-1, -1, -1, 0, 0, 0, 0],
            [1, 0, 0, 1, 0, 0, 0],
            [0, 1, 0, 0, 1, 0, 0],
            [0, 0, 1, 0, 0, 1, 1],
        ]
    )
    q = np.array([-3, 1, 1, 1])
    assert q @ np.linalg.solve(d @ d.T, q) / 18 == pytest.approx(1 / 6)
    for n in range(1, 5):
        words = np.array(list(product([0, 1, 4, 5, 6], repeat=n)))
        charges = np.asarray(t.CHARGE_THIRDS)[words]
        for region in combinations(range(4), n):
            r = d[list(region)]
            a = (charges * (charges @ np.linalg.inv(r @ r.T))).sum(axis=1) / 18
            for c, u, low in t.EXTREMES:
                shift = np.array([0, c, c, c, u, low, u + low], float)[words].sum(
                    axis=1
                )
                assert min(a + shift) > -1e-12


def test_sign_reports_only_the_sum():
    # Synthetic meter inputs, without replaying the star dynamics.
    for p, stock in ((0.25, 0), (0.7, 0.16)):
        x = p * (1 / 6 + stock) / t.G
        assert t.star_sum(p, x, p / 6) == pytest.approx(stock)
    with pytest.raises(ValueError):
        t.star_sum(0, 0, 0)

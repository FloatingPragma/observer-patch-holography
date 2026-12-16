"""Reciprocal pilot ratios, gain controls and the remaining scale ambiguity."""

import json
from fractions import Fraction as F
from math import log

from . import q_reciprocal as r


def test_charged_background_and_reciprocal_ratios():
    result = r.report()
    assert json.loads(json.dumps(result, default=str)) == json.loads(r.OUT.read_text())
    assert result["manifest"] == (
        "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )
    g = r.q.apparatus()[0].chart
    assert g.index[r.BRIDGE[::-1]] == 10
    assert r.neighbours(g, r.Q).isdisjoint({r.B, 10})
    assert 10 not in r.neighbours(g, r.B)
    rows = result["receiver_sender_read_amplitude"]
    assert len(rows) == 17
    # Independently eliminate the momentum in c4, using raw E in thirds.
    h, kappa = F(1, 3), 18
    for word, raw in zip(("AD", "AC", "BD", "BC"), (3, 41, -37, 1), strict=True):
        entry = result["outcomes"][word]
        assert [81 * x for x in entry["bridge_blank_Q_minus2B_both"]] == [
            raw,
            raw + 9,
            raw - 9,
            raw,
        ]
        assert entry["K_Q_over_K_B"] == [1, 1]
        for (i, j, d, amp), gain in zip(rows, entry["gains"], strict=True):
            assert g.index[d] == i
            count = sum(g.index[edge[::-1]] == j for edge in g.boundary[i])
            kinetic = g.area[i] / (kappa * h)
            assert kinetic == (F(1, 3) if i == r.M else F(1, 6))
            assert gain == (count * h / kappa) / kinetic
            assert gain * amp >= F(1, 9)


def test_changed_reciprocal_action_and_directed_error():
    g = r.q.apparatus()[0].chart

    def gains(scale):
        # Give Q's kinetic term and all of its incident springs the same factor.
        table = {}
        for i, j, _, _ in r.design(g):
            w = sum(g.index[d[::-1]] == j for d in g.boundary[i])
            k = 9 * g.area[i]
            table[i, j] = F(
                w * (scale if r.Q in (i, j) else 1), k * (scale if i == r.Q else 1)
            )
        return table

    ref, changed = gains(1), gains(2)
    assert all(changed[i, j] == ref[i, j] for i, j in changed if i in (r.Q, r.B))
    assert changed[r.M, r.Q] - 2 * changed[r.M, r.B] == F(1, 9)
    assert r.ratio(changed, r.MAIN) == r.ratio(changed, r.HELD) == 2
    ref[r.M, r.Q] *= 2
    assert r.ratio(ref, r.MAIN) == 2 and r.ratio(ref, r.HELD) == 1


def test_precision_and_variable_scalar_normalization():
    delta = F(9, 10**6)
    bound = ((1 + delta) / (1 - delta)) ** 5
    assert 7701.63 < log(2) * (bound + 1) / (2 * (bound - 1)) < 7701.64

    # Isotropic scale s at each site, with unit reference duration and area.
    # All four choices keep K and each diagonal of G fixed.
    def equivalent_area(s):
        n, area, z = s, s**2, 1 / (6 * s)
        kinetic = z * area / n
        directional = z * n * area / s**2
        assert kinetic == directional == F(1, 6)
        return area

    # Opposite changes of N from Y to X preserve the observed action.
    y = (equivalent_area(F(2)), equivalent_area(F(1)))
    x = y[::-1]
    assert [a - b for a, b in zip(x, y, strict=True)] == [-3, 3]

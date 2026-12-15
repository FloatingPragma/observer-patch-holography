"""Independent cut prices, reversibility, charge reach and the initial tagged rate."""

from functools import lru_cache
from itertools import combinations
import json

import numpy as np
import pytest

from . import single_extension as m

RECEIPT = json.loads(m.OUT.read_bytes())


def rungs(x, q):
    # Integral from the left with the parked charge, including the long prefix.
    run = q.cumsum(1)[:, :-1]
    total = q.sum(1)
    return total**2 * x[:, 0] + (np.diff(x) * (run - total[:, None]) ** 2).sum(1)


@pytest.mark.parametrize("side", "NP")
def test_whole_inventory(side):
    orders = []
    for weak in combinations(range(9), 3):
        for special in weak:
            q = np.ones(9, int)
            q[list(weak)] = -3 if side == "N" else 0
            q[special] = 0 if side == "N" else -3
            orders.append(q)
    x = np.repeat(list(combinations(range(444, 456), 9)), 252, axis=0)
    q = np.tile(orders, (220, 1))
    assert rungs(np.arange(9)[None, :], np.array(orders)).min() == (
        12 if side == "N" else 11
    )
    y, s = m.move(x, q, side)
    base = x - 196
    assert y.min() >= 56 and y.max() <= 451
    np.testing.assert_array_equal(
        rungs(base, q) - rungs(x, q), 0 if side == "N" else -1764
    )
    np.testing.assert_array_equal(
        rungs(y, q) - rungs(base, q), 288 if side == "N" else -576
    )
    gaps = np.diff(y) - np.diff(x)
    assert np.all((gaps == 0) | (gaps == 288)) and (gaps.sum(1) == 288).all()
    # Reconstruct the shifts from *only* the outgoing charged positions.
    rows = len(x)
    charged = y[q != 0].reshape(rows, -1)
    cut = np.diff(charged) > 280
    assert (cut.sum(1) == 1).all()
    prefix = q[q != 0].reshape(rows, -1).cumsum(1)[:, :-1][cut]
    np.testing.assert_array_equal(prefix, s)
    first_right = charged[:, 1:][cut]
    to_left = y < first_right[:, None] - 100
    np.testing.assert_array_equal(
        y - 96 * np.where(prefix == 2, 2, 1)[:, None] + 288 * to_left, base
    )
    tagged = (
        ((x == 448).sum(1) == 0)
        & ((x == 452).sum(1) == 0)
        & ((x < 448).sum(1) == 3)
        & ((q == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
    )
    assert tagged.sum() == 324
    assert (gaps[tagged][:, [2, 5]].sum(1) == 288).all()
    if side == "P":
        assert (((y - base) * q).sum(1) == 0).all()
        wrong = tagged & (s == 1)
        assert wrong.sum() == 108
        np.testing.assert_array_equal(
            rungs(y[wrong] + 96, q[wrong]) - rungs(base[wrong], q[wrong]), 288
        )


def test_observed_lines_and_receipt():
    assert m.report() == RECEIPT
    receipt = json.loads(m.d.OUT.read_bytes())
    _, slot = m.d.launch.n.chart()
    for side in "NP":
        w, v, even = m.d.free(side, slot)
        x, q = m.d.charge(w)
        y, s = m.move(x, q, side)
        # The last two visits only append the electric phase.
        v *= np.exp(-2j * rungs(x, q)[:, None, None] / 108)
        left = (y - y[:, :1] < 100).sum(1)
        wide = (np.diff(y)[:, [2, 5]] > 1).all(1)
        joint = (
            wide
            & ((np.diff(y)[:, [2, 5]] - np.diff(x)[:, [2, 5]]) == 288).any(1)
            & ((q == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
            & (np.diff(x)[:, [2, 5]] > 1).all(1)
        )
        assert np.isin(left[joint], [3, 6]).all()
        marks = receipt[side]["tagged"]
        for mask, rows, limit in [
            (joint, marks, 0.00618 if side == "N" else 0.00423),
            (joint & (left == 6), marks[:1], 0.0002 if side == "N" else 0.000027),
        ]:
            a = (even @ v[mask]).reshape(-1, 2)
            g = a.conj().T @ a
            reference = np.sum([row["frequency"] for row in rows], axis=0)
            np.testing.assert_allclose(m.d.t.facts(g), reference, rtol=0, atol=4)
            assert np.linalg.eigvalsh(g)[0] - 2e-7 > limit
        assert set(s[joint]) == ({1, -1} if side == "N" else {1, 2})


def test_independent_dynamic_envelopes():
    # Use charge-only move/stay support directly instead of site images.
    _, slot = m.d.launch.n.chart()
    q = np.zeros((13860, 15), np.int8)
    for j, live in enumerate(combinations(range(2, 14), 8)):
        q[28 * j : 28 * (j + 1), list(live)] = 1
        for k, low in enumerate(combinations(live, 2)):
            q[28 * j + k, list(low)] = -3
    for t in range(1, 8):
        for x in np.flatnonzero(slot[246:260] == t):
            alt = q[q[:, x] != q[:, x + 1]]
            alt[:, [x, x + 1]] = alt[:, [x + 1, x]]
            q = np.vstack((q, alt))
            key = ((q == 1) + 2 * (q == -3)) @ (3 ** np.arange(15))
            q = q[np.unique(key, return_index=True)[1]]
    assert len(q) == 53340
    assert int((q.cumsum(1) ** 2).sum(1).max()) == RECEIPT["N_compact_ceiling"] == 263

    @lru_cache(None)
    def dp(width, plus, low, field):
        if width == 1:
            return 0
        choices = []
        for n, l_count, charge in [(1, 0, 1), (0, 1, -3), (0, 0, 0)]:
            if n <= plus and l_count <= low and plus + low - n - l_count < width:
                choices.append(
                    (field + charge) ** 2
                    + dp(width - 1, plus - n, low - l_count, field + charge)
                )
        return max(choices)

    assert RECEIPT["compact"] == [246, 260]
    assert RECEIPT["N_wide_floor"] == 288
    assert RECEIPT["P_compact_floor"] == 2225
    assert RECEIPT["P_wide_ceiling"] == 2060
    for s, key in enumerate(["N_and_P_prefix_1", "P_prefix_2"], 1):
        part = RECEIPT[key]
        a, b = part["left"]
        c, e = part["right"]
        assert (b - a + e - c) * 18 - 2 * (c - b) <= -82
        for low in (0, 1):
            n = s + 3 * low
            cap = dp(b - a + 1, n, low, -3) + dp(e - c + 1, 6 - n, 1 - low, s - 3)
            assert cap + 9 * a + (c - b) * (s - 3) ** 2 == part["P_caps"][low]

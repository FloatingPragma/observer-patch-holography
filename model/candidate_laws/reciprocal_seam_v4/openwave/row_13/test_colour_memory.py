"""Check the lost-register channel in the full word basis and replay the guide."""

import json
from itertools import combinations

import numpy as np

from . import colour_memory as c


def test_integer_erasure_maps():
    # The determinant products span the singlets and are closed up to signs
    # under relabelling, so it suffices to trace the first one and first two.
    w = np.indices((3,) * 6).reshape(6, -1)

    def det(a, b, d):
        return (b - a) * (d - a) * (d - b) // 2

    z = np.array(
        [
            det(*w[list(a)]) * det(*w[[i for i in range(6) if i not in a]])
            for a in combinations(range(6), 3)
            if 0 in a
        ]
    )
    assert np.linalg.matrix_rank(z) == 5
    g = z @ z.T
    u = z.reshape(10, 3, 243)
    one = np.einsum("iaj,kbj->ikab", u, u)
    np.testing.assert_array_equal(3 * one, g[:, :, None, None] * np.eye(3))
    v = z.reshape(10, 9, 81)
    two = np.einsum("iaj,kbj->ikab", v, v)
    eye = np.eye(9, dtype=int)
    swap = eye.reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    t = np.einsum("ikab,ba->ik", two, swap)
    np.testing.assert_array_equal(
        24 * two,
        (g + t)[:, :, None, None] * (eye + swap)
        + 2 * (g - t)[:, :, None, None] * (eye - swap),
    )
    eq = sum((w[i] == w[j]).astype(int) for i, j in combinations(range(2, 6), 2))
    np.testing.assert_array_equal(2 * (z * (3 - 2 * eq)) @ z.T, g - t)


def test_fixed_lost_octet_control():
    # Fix 456 in its octet with 45 even. The remaining 123 multiplicity now
    # carries the full qubit. The third singular value test must go blind.
    g, _ = c.flight.t.f.panel("N")
    s = list(c.signs(g))
    values, e = np.linalg.eigh(g.signs[3])
    b = e[:, values > 0]
    assert b.shape == (5, 2)
    assert c.three_margin(b[None], s) < 1e-12
    x, y = g.signs[:2]
    for vector in b.T:
        u = np.stack([vector, x @ vector, y @ vector], axis=1)
        assert np.linalg.matrix_rank(u, tol=1e-12) == 2


def test_four_letter_receipt():
    saved = json.loads(c.OUT.read_bytes())
    old = json.loads(c.flight.OUT.read_bytes())
    got = c.report()
    for key in ("homes", "manifest", "scale"):
        assert got[key] == old[key] == saved[key]
    assert got["lost"] == saved["lost"]
    for side, price, count, lb in [("N", 16, 4, (25, 10)), ("P", 7, 2, (32, 6))]:
        rows = got[side]["rows"]
        assert len(rows) == 12
        assert got[side]["worst_third"] > 2e-5
        assert abs(got[side]["worst_third"] - saved[side]["worst_third"]) < 1e-9
        g, _ = c.flight.t.f.panel(side)
        trans = dict(zip(c.PAIRS, c.signs(g), strict=True))
        for loss, s in trans.items():
            others = sum(u for pair, u in trans.items() if set(pair).isdisjoint(loss))
            np.testing.assert_allclose(s, others + np.eye(5), atol=1e-12)
        for r, s in zip(rows, saved[side]["rows"], strict=True):
            assert (r["word"], r["cost"]) == (s["word"], s["cost"])
            assert min(c.lower([r]), c.lower([s])) > 1e-10
            # 500 units at 10^15 allow 5e-13 on each raw rate, at most
            # 1e-12 on its even remainder, within the 1e-11 branch budget.
            for key in ("layout", "odd"):
                np.testing.assert_allclose(r[key], s[key], atol=500, rtol=0)
        # Check rounding against each replay's own rates. Two valid sets of
        # eigenvectors can put the printed thousandths on opposite sides.
        for arm in (got[side], saved[side]):
            all_rows = arm["rows"]
            cheapest = [r for r in all_rows if r["cost"] == price]
            for subset, value, margin in zip(
                (all_rows, cheapest), arm["per_billion"], lb, strict=True
            ):
                expected = sum(map(c.success, subset)) * 1e9 / c.flight.SCALE
                assert abs(expected - value) <= 0.0005 + 1e-12
                assert c.lower(subset) > margin * 1e-9
        least = [r for r in rows if r["cost"] == price]
        assert len(least) == count
        for subset, label in zip((rows, least), ("all_prices", "least"), strict=True):
            np.testing.assert_allclose(
                np.sum([r["layout"] for r in subset], axis=0),
                old[side][label]["layout"],
                atol=500,
                rtol=0,
            )

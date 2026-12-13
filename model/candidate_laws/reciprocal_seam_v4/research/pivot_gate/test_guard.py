"""Check the price selection, external balance and the unchanged detector."""

from itertools import product

import numpy as np

from .circuit import Word, Q
from .guard import cell, chart, pair, paths, replay


def test_both_price_equalities():
    for i, f, g in product(cell.LABELS, range(-6, 7), range(-6, 7)):
        w = Word(i, 4, 0, f, g)
        d = pair(w, True)
        assert pair(d, True) == w
        assert bool(d.right) == (Q[i] == 0 or f + g == Q[i])
        complete = bool(d.right)
        if d.right:
            for k in cell.LABELS:
                if (k <= 3) != (i <= 3):
                    continue
                turn = d._replace(right=k)
                final = pair(turn, True)
                assert pair(final, True) == turn
                assert bool(final.left) == (Q[k] == 0 or f + g == 2 * Q[i] - Q[k])
                complete &= bool(final.left)
        assert complete == (f + g == (1, 1, 1, 3, -3)[i - 1])


def test_unread_links():
    g, _ = chart()
    _, _, cost, matched = paths(g, "matched")
    assert cost == [10, 10, 10, 23, 23]
    assert sorted(int(m.sum()) for m in matched.values()) == [1, 1, 1, 1, 9]
    _, _, _, relative = paths(g, "matched", True)
    _, _, orig, baseline = paths(g, "unguarded")
    assert orig == [23, 23, 23, 14, 14]
    assert relative.keys() == baseline.keys()
    for key, mask in relative.items():
        np.testing.assert_array_equal(mask, baseline[key])


def test_detector():
    r = replay()
    assert r["probabilities"] == 904320
    rows = r["settings"]
    clean = rows["unguarded"]
    assert clean["absolute"]["rank"] == [9, 10, 12]
    assert clean["absolute"]["max_shift"] < 5e-12
    vacuum = rows["vacuum"]
    assert vacuum["arrived"] == [4] and vacuum["blocked_return"] == [(4, 5)]
    assert vacuum["max_both"] <= 0.2 + 1e-12
    assert vacuum["absolute"]["rank"] == [1, 0, 1]
    assert vacuum["unmarked"]["rank"] == [1, 1, 2]
    by_charge = rows["by_charge"]
    assert by_charge["blocked_return"] == [(4, 5)]
    assert by_charge["absolute"]["rank"] == [5, 8, 9]
    assert by_charge["relative"]["rank"] == [10, 10, 12]
    assert abs(by_charge["relative"]["max_shift"] - 0.1) < 1e-12
    matched = rows["matched"]
    assert matched["min_both"] > 1 - 1e-12
    assert matched["absolute"]["rank"] == [4, 8, 8]
    assert matched["absolute"]["max_shift"] > 0.199
    assert matched["relative"]["rank"] == [9, 10, 12]
    assert matched["relative"]["max_shift"] < 5e-12

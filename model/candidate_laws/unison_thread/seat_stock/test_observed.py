"""Reverse the seat reading from the three paired transaction words."""

from collections import Counter
import json

import numpy as np
import pytest

from model.candidate_laws.unison_thread.seat_stock import observed as o

SAVED = json.loads((o.VIEW / "results.json").read_bytes())


def reverse(labels):
    """Start on upper centres and require both last contacts reciprocal."""
    mid = labels[:, :, 1]
    last = labels[:, :, 2]
    t, b = np.where(mid < np.arange(o.N))
    a = mid[t, b]
    i, j = last[t, a], last[t, b]
    keep = (mid[t, a] == b) & (last[t, i] == a) & (last[t, j] == b)
    seq = np.column_stack([t, a, i, b, j])[keep]
    return seq[np.lexsort((seq[:, 1], seq[:, 0]))]


def state(word):
    return word // 27, word // 9 % 3, word // 3 % 3, word % 3


@pytest.mark.parametrize("key", list(o.PINS))
def test_each_history(key):
    d = o.load(key)
    w = d["words"]
    got = o.summarize(d)
    assert got == SAVED[key]
    rows = reverse(d["lab"])
    np.testing.assert_array_equal(rows, o.shapes(d["lab"]))
    t, a, i, b, j = rows.T
    # Incoming digits of all three contacts independently match earlier slots.
    accepted = (w[t, a, 1] // 27 + w[t, b, 1] // 27) % 2 == 1
    accepted &= (w[t, i, 2] // 27 == 1) & (w[t, j, 2] // 27 == 1)
    np.testing.assert_array_equal(accepted, o.eligible(rows, w))
    # Erase all six reports of every tested fork in the packed panel at once.
    # If eligibility depends on any of the protected words this may change it.
    packed = o.packing(rows)
    tags = (rows[packed, 1:] + o.N * rows[packed, :1]).ravel()
    assert len(set(tags)) == len(tags)
    erase = w.copy()
    times = rows[packed, :1]
    erase[times, rows[packed, 1:], 2] = 255
    erase[times, rows[packed, 1::2], 1] = 255
    np.testing.assert_array_equal(o.eligible(rows[packed], erase), accepted[packed])
    # All close reports must reduce to the actual sign of the offered split.
    for n, ((t, a, i, b, j), event) in enumerate(
        zip(rows[accepted], got["events"], strict=True)
    ):
        label, left, wing_a, right, wing_b, q, source, seat, kept, *rest = event
        assert [label, left, wing_a, right, wing_b] == [t + 1, a, i, b, j]
        signs = rest[:3]
        assert rest[3:] == d["hand"][t, [a, i, b, j]].tolist()
        assert kept == packed[accepted][n]
        assert q == int(w[t, a, 1] // 27 + w[t, b, 1] // 27) - 2
        assert source == (2 if w[t, a, 1] // 27 == 1 else 0)
        for k, (h, p, slot) in enumerate(((a, b, 1), (a, i, 2), (b, j, 2))):
            x, y, z, r = state(int(w[t, h, slot]))
            assert (y, x, r, z) == state(int(w[t, p, slot]))
            assert signs[k] == np.sign(d["lo"][n, k] - d["hi"][n, k])
            if (x + y) % 2:
                assert z - r == signs[k] * (1 if h < p else -1)
            else:
                assert x == y == z == r == 1
        assert seat // 2 == int(w[t, a, 1] // 3 % 3 == 1)
        assert (seat == 1) == (w[t, a, 2] in (12, 68))
        assert (seat == 3) == (w[t, b, 2] in (12, 68))
    # Reversing the decisive split must be detectable.
    ix = np.flatnonzero(accepted)
    lo = d["lo"].copy()
    hi = d["hi"].copy()
    lo[0, 0], hi[0, 0] = hi[0, 0], lo[0, 0]
    with pytest.raises(ValueError, match="wrong seat"):
        o.measure(w, rows[ix], lo, hi)


def test_identical_fork_four_real_outcomes():
    key = "L3-1513001"
    w = o.load(key)["words"]
    selected = [r for r in SAVED[key]["events"] if r[1:7] == [201, 206, 262, 268, 1, 2]]
    assert Counter(r[7] for r in selected) == {0: 8, 1: 4, 2: 8, 3: 7}
    joint = set()
    for row in selected:
        t, a, i, b, j = row[:5]
        assert row[8]
        inside = tuple(w[t - 1, a, 1:])
        outside = tuple(w[t - 1, b, 1:])
        joint.add((inside, outside))
    # At fixed entry, the joint contact words realize exactly four outcomes.
    assert len(joint) == 4
    assert sorted(Counter(x for x, y in joint).values()) == [1, 1, 2]
    # Coarsening inside to a single presence bit gives a different count.
    assert sorted(Counter(x[0] for x, y in joint).values()) == [2, 2]
    assert sorted(Counter(x for x, y in {(x, y[0]) for x, y in joint}).values()) == [
        1,
        1,
        1,
    ]


def test_overlapping_forks():
    # The final comparison of 138 with 185 also belongs to another shape.
    key = "L3-1503001"
    early = [r for r in SAVED[key]["events"] if r[0] == 3 and r[1] in (138, 185)]
    assert [r[1:5] for r in early] == [[138, 185, 141, 143], [185, 138, 187, 184]]
    assert [r[8] for r in early] == [1, 0]
    # Both reported late changes can be quiet on the same shared contact.
    assert all(r[7] != 1 for r in early)

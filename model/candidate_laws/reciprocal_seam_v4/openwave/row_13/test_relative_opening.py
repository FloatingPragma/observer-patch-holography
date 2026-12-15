"""Independent ordered-charge tests, including false positives for a group split."""

from itertools import combinations
import json

import numpy as np

from . import relative_opening as m
from . import escape_work as e


def test_blank_axis_and_signed_gain():
    x = np.arange(444, 453)[None, :]
    for side in "NP":
        q = np.array(list(e.orders(side)))
        total = int(q[0].sum())
        s = q.cumsum(1)[:, :-1]
        f = s * (s - total)
        if total:
            assert ((f == -2).sum(1) <= 6).all() and f.sum(1).min() == -12
        # Recompute paired prices as a sum over oriented mobile pairs.
        for j in range(9):
            y = x - 196 - np.where(np.arange(9) < j, 60, 0)
            for z, coeff in zip(q, f, strict=True):
                r = m.compare(y[0], z)
                assert sum(r) == 502 * total**2 + 2 * int(np.diff(y[0]) @ coeff)
                shifted = m.compare(y[0] + 3, z)
                assert np.array_equal(
                    np.subtract(shifted, r), [3 * total**2, -3 * total**2]
                )
    for q in e.orders("P"):
        direct = x[0] - 196
        open_arm = m.flight.move(x, q[None, :], "P")[0][0]
        opened = sum(m.compare(open_arm, q))
        assert all(
            opened - sum(m.compare(direct, q, 455 - shift)) == -1152 + 9 * shift
            for shift in (0, 128, 129)
        )


def test_receipt_control_and_order_extrema():
    ref = json.loads(m.OUT.read_bytes())
    assert ref == m.report()
    assert ref["stop"] == 21
    blank, broad, internal = ref["controls"]
    assert broad["readings"] == internal["readings"] == [1907, 1895]
    assert sum(broad["readings"]) - sum(blank["readings"]) == -692
    assert max(np.diff(broad["places"])) == 30
    for rec, gap in ((broad, 29), (internal, 0)):
        assert (np.diff(rec["places"])[[2, 5]] - 1 == gap).all()
    # Reverse the physical panel, then use the earliest independent one-sided
    # price proof on that orientation. For the relative price use direct
    # enumeration of charge orders and put spare places at a worst cut.
    data = m.flight.report()
    mirrors, pairs = [], []

    def maximum(width, n, low, start):
        out = []
        for indices in combinations(range(n + low), low):
            a = np.ones(n + low, int)
            a[list(indices)] = -3
            s = start + np.r_[0, a.cumsum()]
            f = s * (s - 3)
            out.append(f[1:-1].sum() + f.max() * (width - len(a)))
        return max(out)

    for s, key in enumerate(["N_and_P_prefix_1", "P_prefix_2"], 1):
        a, b = data[key]["left"]
        c, d = data[key]["right"]
        mirrors.append([])
        pairs.append([])
        for low in (0, 1):
            n = s + 3 * low
            mirrors[-1].append(
                (502 - d) * 9
                + m.flight.panel_max(502 - d, 502 - c, 6 - n, 1 - low, -3)
                + (c - b) * s**2
                + m.flight.panel_max(502 - b, 502 - a, n, low, -s)
            )
            pairs[-1].append(
                maximum(b - a + 1, n, low, 0)
                - 2 * (c - b)
                + maximum(d - c + 1, 6 - n, 1 - low, s)
            )
    assert mirrors == ref["P_reversed_wide_max"] and np.max(mirrors) == 1977
    assert pairs == ref["P_relative_wide_max"] and np.max(pairs) == -358
    assert (
        ref["P_reversed_compact_min"] == 2189 and ref["P_relative_compact_min"] == -24
    )

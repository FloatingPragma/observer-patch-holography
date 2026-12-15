"""Check the score as an operator on every nine-holder singlet."""

from fractions import Fraction as F
from itertools import product
import json

import numpy as np

from . import class_screen as c


def test_all_singlet_columns_and_remote_counts():
    n = c.n
    w, words, *_ = n.basis()
    gram = w.T @ w
    for region in ("GHI", "BFA"):
        x, y, z = region
        a, b, d = n.swap(x + y), n.swap(y + z), n.swap(x + z)
        sym6 = n.EYE + a + b + d + a @ b + b @ a
        mixed3 = 2 * n.EYE - a @ b - b @ a
        # 120 times the expected coefficients from the 10 and 8 sectors.
        for r, left, right in [
            (x, 80 * n.EYE, 0 * n.EYE),
            (x + y, 60 * n.EYE - 20 * a, 30 * (n.EYE + a)),
            (region, 20 * sym6 + 20 * mixed3, 6 * sym6 + 15 * mixed3),
        ]:
            inside = words[:, [n.LABELS.index(k) for k in r]]
            outside = words[:, [i for i, k in enumerate(n.LABELS) if k not in r]]
            remote = 3 - np.stack([(outside == j).sum(1) for j in range(3)], axis=1)
            np.testing.assert_array_equal(
                remote, np.stack([(inside == j).sum(1) for j in range(3)], axis=1)
            )
            scores = np.array([[int(120 * u) for u in c.score(row)] for row in inside])
            for i, m in enumerate((left, right)):
                np.testing.assert_array_equal(w.T @ (scores[:, i, None] * w), gram @ m)


def test_margins_and_minimum_cuts():
    data = c.report()
    assert json.loads(c.OUT.read_text()) == json.loads(json.dumps(data, default=str))
    assert data["uniform_margin"] == [F(-4, 9), F(1, 3)] and 27 > 16
    assert data["uniform_I3"] == [F(4, 3), F(-2, 3)]
    assert data["symmetric_outer"]["accept"] == F(2, 3)
    assert data["symmetric_outer"]["margin"] == [0, F(-1, 8)]
    assert [
        data["colour_entropy_change"][r]["log3_coefficient"] for r in ("GHI", "BFA")
    ] == [F(449, 62720), F(701, 62720)]

    # Reassign the three optimal pair cuts to four feasible cuts.
    def relabel(x):
        return tuple(x == a for a in (6, 5, 3)) + (x != 0,)

    for x, y in product(range(8), repeat=2):
        assert (
            sum(i != j for i, j in zip(relabel(x), relabel(y), strict=True))
            <= (x ^ y).bit_count()
        )

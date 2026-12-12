"""Compare the order partitions read from the divergence after propagation."""

from fractions import Fraction as F
from itertools import product
import sys

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit import acquire
from model.candidate_laws.reciprocal_seam.openwave.row_01.closed_hosts.measure import (
    MANIFEST,
    NPZ,
    RELEASE,
)

OPEN = ((1, 3), (10, 11), (25, 66))
# Move both newly formed and spectator stocks along overlapping, fixed routes.
ROUTE = ((1, 25), (25, 66), (28, 66), (18, 28), (1, 18))
WRITERS = ((0, -3), (F(-3, 4), F(-9, 4)), (1, -4), (F(-3, 2), F(-3, 2)))


def check(mounted=False):
    t, c, a, d, strict, h = acquire.chart(1, mounted)
    assert (
        h == NPZ and acquire.native.RELEASE == RELEASE and acquire.PINS[0] == MANIFEST
    )
    assert strict == dict.fromkeys(OPEN, 1) and list(t.owners) == list(range(80))
    assert not c.getrow(t.seams.index((17, 19))).nnz
    assert (d @ c).nnz == 0
    # Explicit rational displacement. Work on differences from an arbitrary
    # initial field, so a common incoming radiation packet cancels throughout.
    # An elementary face step adds a boundary, with zero divergence.
    D = d.toarray().astype(int).astype(object)
    C = c.toarray().astype(int).astype(object)
    A = np.array([F(round(z * 6), 6) for z in a], object)
    terms = repair_terms(6, 0)
    assert len(terms) == 4 and all(abs(F(w.amplitude)) == F(1, 2) for w in terms)
    for u, v in WRITERS:
        q = [F(x) for x in (0, 1, 1, 1, u, v, -3)]
        sectors = {}
        for word in product(terms, repeat=3):
            stock = [0] * 80
            for a, _ in OPEN:
                stock[a] = 6
            stock[28] = stock[18] = 1
            e = np.full(len(t.seams), F(0), object)
            phi = np.full(len(A), F(0), object)
            for i, (a, b) in enumerate(OPEN + ROUTE):
                w = word[i] if i < 3 else swap_term(stock[a], stock[b])
                j = q[w.left] - q[stock[a]]
                assert j == q[stock[b]] - q[w.right]
                stock[a], stock[b] = w.left, w.right
                e[t.seams.index((a, b))] += j
                phi -= C.T @ e / 3
                e += C @ (phi / A) / 3
            total = D @ e
            orders = tuple(w.left for w in word)
            assert sectors.setdefault(orders, tuple(total)) == tuple(total)
            assert total[17] == total[19] == 0
        assert len(sectors) == 8
        count = len(set(sectors.values()))
        assert count == (1 if u == v else 8)
        print("weak", u, v, "divergence sectors", count)
    angles = [-2 * F(1, 3) * (v - u) / 18 for u, v in WRITERS]
    assert angles == [F(1, 9), F(1, 18), F(5, 27), 0]
    print("bridge turns in radians", *angles)


if __name__ == "__main__":
    check("--archive" in sys.argv)

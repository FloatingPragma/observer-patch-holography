"""Independent Gauss solve and booking check on both mirror geometries."""

from itertools import product
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_02.mirror_anchor import (
    measure as m,
)


def test_mirror():
    m.prepare()
    report = m.dwell()
    assert [x[1] for x in report[m.ORIGINAL]] == [32, 14, 23, 23, 23, 23, 14, 32]
    assert [x[1] for x in report[m.MIRROR]] == [23, 14, 14, 23, 16, 7, 7, 16]
    assert [x[2] for x in report[m.MIRROR]] == [14] * 4 + [7] * 4
    incidence = np.zeros((11, 10))
    for i, (x, y) in enumerate(m.fixture.TREE):
        incidence[x, i] = 1
        incidence[y, i] = -1
    # Exchange the four labels in order along the simple path between
    # the two far sites. Each list exchanges the endpoints, restoring
    # every intermediate owner and all spectator colours.
    order = (7, 1, 3, 9)
    start = m.site_labels(m.MIRROR, ((m.U, m.L), (m.U, m.L)))
    pending = [start]
    seen = set()
    while pending:
        labels = pending.pop()
        sig = tuple(labels[i] for i in order)
        if sig in seen:
            continue
        seen.add(sig)
        for path in [(4, 3, 2, 1), (0, 5), (7, 8)]:
            w = labels.copy()
            for k in path + path[-2::-1]:
                a, b = m.fixture.TREE[k]
                f = list(m.read(w))
                t = m.swap_term(w[a], w[b], f[k])
                w[a], w[b], f[k] = t.left, t.right, t.flux
                charge = [m.CHARGE_THIRDS[w[j]] for j in range(11)]
                np.testing.assert_array_equal(incidence @ f, charge)
                np.testing.assert_allclose(
                    np.linalg.solve(incidence[1:], charge[1:]), f, atol=1e-12
                )
            assert all(w[k] == start[k] for k in start if k not in order)
            pending.append(w)
    assert seen == {w for w in product((m.U, m.L), repeat=4) if w.count(m.L) == 2}

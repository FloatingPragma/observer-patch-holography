"""Forward branches and real log scores independent of prime factorization."""

import json
from math import log, sqrt

import numpy as np

from . import layer_entropy as e
from .test_live_overlap import simulate


def test_two_fresh_appointments():
    n = e.source.n
    a, b, c = [
        n.ID[n.WORDS.index(tuple(map(int, s)))] for s in ("000444", "004404", "040044")
    ]
    d0 = 1j * (np.outer(a, b - c) - np.outer(b - c, a))
    d2 = n.A @ (n.B @ d0 @ n.B.conj().T) @ n.A.conj().T
    v, u = e.p.reg.directions()
    table = e.changes()
    for rev in (False, True):
        np.testing.assert_array_equal(simulate(n.ID, rev) * 2, e.p.live.BLANK)
        for t, d in enumerate((d0, d2)):
            for h, j in ((d, t), (v, 2), (u, 3)):
                sign = -1 if rev and j < 2 else 1
                np.testing.assert_array_equal(32 * simulate(h, rev), sign * table[:, j])


def test_clean_reports_and_gaps():
    saved = json.loads(e.OUT.read_text())
    assert e.receipt() == saved
    table = e.changes()
    groups = set(e.p.partitions(8))
    assert len(groups) == 4140
    tally = np.zeros((2, 2), dtype=int)
    ratios = []
    for bins in groups:
        scores = np.zeros(8)
        for block in bins:
            scores[list(block)] = -log(sum(e.p.live.BLANK[j] for j in block) / 40)
        x, y, v, u = scores @ table / 32
        if abs(v) + abs(u) < 1e-10:
            tally[int(abs(x) > 1e-10), int(abs(y) > 1e-10)] += 1
            if x > 1e-10:
                assert bins == ((0, 2), (1, 3, 4, 5, 6, 7))
                assert abs(x - log(21 / 19) / 2) < 1e-12
        if abs(x) > 1e-10:
            ratios.append((x, y / x))
    assert tally.tolist() == [[12, 23], [23, 0]]
    assert len(ratios) == 3138 and sum(x > 0 for x, _ in ratios) == 409
    for target, gap in ((2, 0.01569), (1 + 2 / sqrt(5), 0.00437)):
        closest = min(abs(r + target) for _, r in ratios)
        assert gap < closest < gap + 0.00001

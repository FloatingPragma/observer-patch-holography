"""Read the two exported meters against native releases, including an intact stock."""

from functools import cache
from itertools import combinations

import numpy as np

from ...dynamics import Sector, WORK_PER_PHASE
from . import exchange_meter as e, face_meter as face, tree_orders, tree_volume


def release(key, field, sites, pairs, intact):
    _, _, upper, edges, flux = tree_volume.panel([key], field)
    base = [5 if c in "AC" else 4 for c in key[1]]
    words = []
    for i in upper[0]:
        w = base.copy()
        w[i] = 0
        words.append(tuple(w))
    initial = base if intact else words[0]
    s = Sector(edges[0], dict(enumerate(initial)), flux[0])
    x = s.launch()
    if not intact:
        x[[s.words.index(w) for w in words]] = [1 + 2j, -1, 1j]
        x /= np.linalg.norm(x)
    score = np.empty(5)
    for count, layer in enumerate(s.layers):
        y = s.evolve(count, x)
        for j in layer:
            score[j] = s.work(y, [j])["exchange"] / WORK_PER_PHASE
    hist, joint = np.zeros(8), np.zeros(4)
    for w, p in s.distribution(2 * len(s.layers), x).items():
        code = sum(1 << b for b, h in enumerate(sites) if w[h] == 5)
        hist[code] += p
        for j, (a, b) in enumerate(pairs):
            if w[a] == w[b] == 5:
                joint[j] += p
    return score, hist, joint


def test_native_contrasts(monkeypatch):
    # Authenticate the same two index files once for all six comparisons.
    monkeypatch.setattr(tree_orders, "groups", cache(tree_orders.groups))
    monkeypatch.setattr(tree_orders, "unpack", cache(tree_orders.unpack))
    for group in (4076866754, 4078072624, 4089041141):
        key, homes = tree_volume.find(group)
        meter = face.lookup(group)
        sites = [homes.tolist().index(h) for h in meter["readers"]]
        assert all(h in pair for h, pair in zip(sites, key[0][:3], strict=True))
        assert (meter["field_gap"] > 2 * e.TOL) == (group == 4078072624)
        assert meter["price_bound"] < e.BUDGET
        for field in (0, -1):
            ref = meter["fields"][str(field)]
            table = e.lookup(group, field)
            assert meter["edges"] == table["order"] == [key[0][j] for j in key[2]]
            short = table["readers"]["short"]
            pairs = [list(combinations(range(6), 2))[j] for j in short["indices"]]
            assert len(set(pairs)) == 4
            base, hist0, joint0 = release(key, field, sites, pairs, True)
            cost, hist, joint = release(key, field, sites, pairs, False)
            np.testing.assert_allclose(ref["reference"], hist0, atol=1e-12, rtol=0)
            np.testing.assert_allclose(short["baseline"], joint0, atol=1e-12, rtol=0)
            lo, hi = ref["field_interval"]
            assert lo - 1e-12 <= hist[meter["field_word"]] <= hi + 1e-12
            targets = np.r_[cost - base, (cost - base).sum()]
            face_reading = ref["weights"] @ (hist - hist0)
            pieces = table["contacts"]["short"]
            four = np.vstack((pieces["weights"], short["weights"])) @ (joint - joint0)
            for estimate in (face_reading, four):
                np.testing.assert_allclose(estimate, targets, atol=1e-9, rtol=0)
            if group == 4089041141:
                # The quiet contacts both see L-L before any touching strict turn.
                assert key[1:] == ("DAADAD", [3, 0, 4, 1, 2])
                assert max(abs(targets)) < 1e-12
                assert max(abs(hist - hist0)) > 1e-4
            else:
                assert targets[-1] > 0.01

"""Independent geometry and full-word witnesses for the angular minimum."""

from collections import Counter
from itertools import combinations

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_angular as a


def test_local_bounds_and_cover():
    a.comparison()
    adj = np.zeros((12, 12), dtype=int)
    for i, j in a.CELL_SEAMS:
        adj[i, j] = adj[j, i] = 1
    distant = (adj@adj > 0) & (adj == 0) & ~np.eye(12, dtype=bool)
    opposite = (1-adj-distant-np.eye(12, dtype=int))
    assert np.all(opposite.sum(axis=0) == 1) and np.array_equal(opposite@adj, distant)
    rim, chord, spoke = Counter(), Counter(), Counter()
    for x in range(12):
        near = np.flatnonzero(adj[x])
        assert len(near) == 5 and np.all(adj[np.ix_(near, near)].sum(axis=1) == 2)
        for i, j in combinations(near, 2):
            (rim if adj[i, j] else chord)[i, j] += 1
        for y in near:
            spoke[tuple(sorted((x, y)))] += 1
    assert spoke == rim == Counter({(i, j): 2 for i, j in combinations(range(12), 2) if adj[i, j]})
    assert chord == Counter({(i, j): 2 for i, j in combinations(range(12), 2) if distant[i, j]})
    # 800/233 exceeds 5-sqrt(10)/2.
    assert 4*(5*233-800)**2 < 10*233**2


def test_complete_exchange_and_rotation_blocks():
    assert a.low_columns() == {0: 3832012800, 12: 609638400, 22: 124185600, 24: 78382080,
                               30: 24883200, 33: 8981280, 36: 8709120}
    g, h = a.actions()
    assert sorted(a.w.ob.character(p) for p in h) == [0]*3+[1]*8+[4]
    for group in (g, h):
        elements = {tuple(p) for p in group}
        assert len(elements) == len(group)
        assert all(tuple(p[q]) in elements for p in group for q in group)
    assert [a.restriction(n, g, h) for n in (2, 3, 4)] == [(7, 1, 5), (110, 3, 104), (45, 1, 43)]


def test_two_minimizing_doublets_by_full_word_exchanges():
    # Keep coefficients of 1 and 1/sqrt(10) separate, without rounding.
    h, c, _ = a.w.chamber()
    v = c[:, np.flatnonzero(c.any(axis=0))[0]].astype(np.int64)
    pair = np.column_stack([v, 10*v-h@v])
    p = np.zeros((12, 12, 2), dtype=np.int64)
    for row, (i, j) in zip(pair, a.w.PAIRS, strict=True):
        p[i, j] = p[j, i] = row
    gram = pair.T@pair
    assert not p.sum(axis=0).any() and gram[0, 0]*gram[1, 1] > gram[0, 1]**2
    words = a.inventory()
    i = np.nonzero(words == 1)[1]
    j, k = np.nonzero(words == 2)[1].reshape(-1, 2).T
    out = 2*p[j, k]-p[i, j]-p[i, k]
    other = np.zeros_like(out)
    for d in np.nonzero(words == 3)[1].reshape(-1, 5).T:
        other += 2*p[i, d]-p[j, d]-p[k, d]
    alt = 9*other-5*out
    assert not alt.reshape(660, 126, 2).sum(axis=1).any()
    assert np.array_equal(out.T@out, 126*66*(pair.T@pair))
    assert np.array_equal(alt.T@alt, 126*13200*(pair.T@pair))
    cols = np.column_stack([out, alt])
    key = 4**np.arange(12, dtype=np.int64)
    _, group = np.unique(np.where(words == 1, 2, words)@key, return_inverse=True)
    lowered = np.zeros((group.max()+1, 4), dtype=np.int64)
    np.add.at(lowered, group, cols)
    assert not lowered.any()
    keys = words@key
    order = np.argsort(keys)
    action = np.zeros_like(cols)
    for x, y in a.CELL_SEAMS:
        target = keys+(words[:, y]-words[:, x])*(key[x]-key[y])
        moved = order[np.searchsorted(keys[order], target)]
        assert np.array_equal(keys[moved], target)
        action += cols-cols[moved]
    assert np.array_equal(action, 10*cols-cols[:, [1, 0, 3, 2]]*[1, 10, 1, 10])

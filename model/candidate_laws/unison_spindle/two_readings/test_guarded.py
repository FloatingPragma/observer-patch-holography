"""Audit the electrical comparison against both appointment orders and a swapped coin."""

import json

import numpy as np

from ...chime import sphere
from ...unison import candidate
from ...unison_loom import reader
from .. import clock_trial as trial
from . import allocation, guarded, panel


def test_transfer_paths():
    root = trial.ROOTS['spindle']
    key = 'L2-7093'
    entry = json.loads((root/'manifest.json').read_bytes())[key]
    info, tape, _ = trial.read(root, key, entry)
    grid = reader.layout(info)
    visits, pairs, indices, _, _ = candidate.appointments(info)
    layers = sphere._layers(pairs, visits)
    c = guarded.response.circuits(grid).turn.sign().toarray()
    last, odd, signs, _ = allocation.appointments(info, tape, grid)
    mask = allocation.pairs(c, last)[-1]
    t, e = allocation.select(odd, mask)
    safe = guarded.safe_contacts(grid, last, t, e, info['passes'])
    assert not safe[:, last].any()
    assert len(e) > 0
    history = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    changed = False
    for j in np.unique(t):
        # Trace paths by sequential appointments in the forward order.
        edges = last[e[t == j]]
        touched = set(grid.pair[edges].ravel())
        blocked = set(last)
        for (u, v), k in zip(pairs, indices, strict=True):
            if u in touched or v in touched:
                touched.update((u, v))
                blocked.add(k)
        assert set(np.flatnonzero(~safe[j])) == blocked
        # Reverse every selected allocation. Neither length nor later readings
        # select which contacts to keep. Replay the following transfer list.
        loads = history[:, j+1, 0]//27
        a, b = grid.pair[edges].T
        np.testing.assert_array_equal(loads[a]-loads[b], signs[j, e[t == j]])
        other = loads.copy()
        other[a], other[b] = loads[b], loads[a]
        np.testing.assert_array_equal(np.bincount(loads), np.bincount(other))
        coins = (tape['lo'][j+1, indices] > tape['hi'][j+1, indices]).astype(int)
        alternative = sphere._pass(other, layers, coins).astype(int)
        low = grid.pair[:, 0]
        slot = grid.slot[:, 0]
        diff = alternative[low, slot] != history[low, j+1, slot]
        assert not diff[safe[j]].any()
        changed |= diff.any()
    assert changed


def test_guarded_archive():
    d = json.loads(guarded.RECEIPT.read_bytes())
    seeds = [f"L2-{group['first']+1000*i}" for group in d['cohorts'] for i in range(group['count'])]
    assert len(set(seeds)) == len(seeds) == 800
    assert set(panel.KEYS).isdisjoint(seeds)
    r = d['results']
    assert r['odd']['usable'] == 149287
    assert r['estimate']['zero'] > allocation.LIMIT
    for test in ('earlier', 'control'):
        assert r[test]['zero'] < allocation.LIMIT
    lo, hi = r['estimate']['intervals'][0]
    assert 0 < lo < 1 < hi < 1.5

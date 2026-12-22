import json

import numpy as np

from . import continuity, field
from .law import HERE
from ..unison_dwell import read


def test_eight_settlements():
    report = continuity.run()
    assert report == json.loads((HERE/'continuity.json').read_bytes())
    assert report['interior'] == dict(
        writes=1167, home_writes=359040, ordinary_failures=0,
        reversed_ordinary_failures=9855, marked_failures=8162,
        writes_with_marked_failure=1080, unchanged_with_nonzero_marked=1429,
        global_marked_failures=0)
    assert sum(t['initial_excess'] != 0 for t in report['trials']) == 7
    assert all(t['witness'] for t in report['trials'])


def test_gauge_change_localized_at_home_19():
    info, tape, signs, _ = read.receive(HERE/'records/L1-7302')
    old, new, gain, marked = continuity.local(info, tape, signs)
    assert old[0,19] == new[0,19] == 1
    assert info['partners'][19] == [17,16,18]
    assert signs[0, [16,19]].tolist() == [-1,1]
    assert gain[0,19].tolist() == [0,-1,1]
    assert marked[0,19].tolist() == [0,1,1]

    # Independent computation of the change in the two-step source pairing
    # at unit step, with vanishing gauge changes at both endpoints.
    n = len(info['faces'])
    sides = sorted((tuple(sorted(set(info['faces'][i]) & set(info['faces'][j]))), i,j)
                   for i,row in enumerate(info['neighbors']) for j in row if i < j)
    left, right = np.array([s[1:] for s in sides]).T
    chi = np.zeros((3,n), int)
    chi[1,19] = 1
    vector_change = chi[1:,right]-chi[1:,left]
    potential_change = chi[:-1]-chi[1:]
    ordinary, signed = field.reports(info, tape, signs)

    def change(j):
        return np.sum(j[:2]*vector_change) + np.sum((old[:2]-1)*potential_change)

    assert change(ordinary) == 0
    assert change(signed) == -2


def test_cycle_invisible_but_one_edge_is_visible():
    info, tape, signs, _ = read.receive(HERE/'records/L1-7302')
    ordinary = field.reports(info, tape, signs)[0][0]
    slots, direction = continuity.endpoints(info)
    ring = {i for i, f in enumerate(info['faces']) if 0 in f}
    assert len(ring) == 5
    start = min(ring)
    here, previous = start, None
    change = np.zeros_like(ordinary)
    for _ in range(len(ring)):
        peers = info['partners'][here]
        there = min((ring & set(peers)) - {previous})
        change[slots[here, peers.index(there)]] = 1 if here < there else -1
        previous, here = here, there
    assert here == start
    assert np.count_nonzero(change) == 5

    def balance(j):
        return np.sum(j[slots]*direction, axis=1)

    np.testing.assert_array_equal(balance(ordinary+change), balance(ordinary))
    change[np.flatnonzero(change)[0]] = 0
    assert np.count_nonzero(balance(ordinary+change) != balance(ordinary)) == 2

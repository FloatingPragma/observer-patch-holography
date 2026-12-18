"""Cross-check repeated legs by propagating the longest marked paths through all parents."""
import json

import numpy as np
import pytest

from . import future_legs as fl


def longest(trips, links, signs):
    # At every commitment store the longest alternating subsequence reaching it.
    # Columns count all endpoints or only endpoints with hand readings.
    a, b, s, d = np.array([t[:4] for t in trips]).T
    ids = np.arange(len(a))
    paths = np.full((len(links), len(a), 2), -1)
    for version, row in enumerate(signs, 1):
        previous = paths
        paths = previous.copy()
        for via in links.T:
            np.maximum(paths, previous[via], out=paths)
        for home, parity in [(b, 0), (a, 1)]:
            k = paths[home, ids]
            usable = np.column_stack((row[home] != 0, np.ones(len(home), dtype=bool)))
            # Any shorter path at this event can add at most one mark.
            paths[home, ids] = k + (usable & (k >= 0) & (k % 2 == parity))
        begin = s+2*d == version
        paths[a[begin], ids[begin]] = 0
    return paths.max(axis=0)


def test_later_signs():
    doc = json.loads((fl.gc.HERE/'gap_clock.json').read_bytes())
    book = json.loads((fl.gc.HERE/'manifest.json').read_bytes())
    groups = {}
    for key, saved in doc['histories'].items():
        rows = fl.read(key, book, saved)
        info, _, signs, _ = fl.gc.receive(fl.gc.HERE/'records'/key)
        paths = longest(rows, np.array(info['neighbors']), signs)
        np.testing.assert_array_equal(paths, [[len(t.later), t.all_legs] for t in rows])
        groups[key] = rows
    assert sum(map(len, groups.values())) == 371
    picked = min(groups['L2-6093'], key=fl.Trip.ceiling)
    assert picked == fl.Trip(152, 215, 1, 7, (46, 69, 98, 116, 123), 21)
    assert .0240337 < picked.ceiling() < .0240338
    signed = fl.panel(groups)
    assert signed['unbounded'] == 71
    assert list(signed['failures'].values()) == [[0, 0, 0], [8, 0, 0], [50, 2, 0], [167, 50, 2]]
    all_events = fl.panel(groups, silent=True)
    assert all_events['unbounded'] == 0
    assert list(all_events['failures'].values()) == [
        [94, 0, 0], [334, 180, 94], [371, 282, 120], [371, 371, 282]]


def test_extent_and_controls():
    # Optical separation is one. Wait any nonnegative time at the relay
    # and on return. Approach the bound with all waits tending to zero.
    for k in (1, 2, 5, 162):
        for wait in (0., .1, 1., 10.):
            end = k+.0001
            v = end+wait
            u = v+1+2*wait
            total = np.log1p(1/u)+np.log1p(1/v)
            assert k*np.expm1(total) < 2
            if wait == 0:
                assert np.log1p(2/k)-total < .0001
        # A shorter chain can preserve the same first two light legs.
        rem = k-.25
        assert np.log1p(2/rem) > np.log1p(2/k) and rem > k-1
    fired = np.ones((11, 2), bool)
    assert fl.trace(fired, 0, 1, 1, 2).later == (7, 9, 11)
    fired[5:, 1] = False
    r = fl.trace(fired, 0, 1, 1, 2)
    assert np.isinf(r.ceiling()) and np.isfinite(r.ceiling(silent=True))
    fired[2, 1] = False
    with pytest.raises(ValueError, match='reset'):
        fl.trace(fired, 0, 1, 1, 2)

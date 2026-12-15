"""Direct charge and seven-visit calibrations independent of the matrix certificates."""

import json

import numpy as np
from scipy.linalg import expm

from . import fragment_flight as flight
from . import fringe_gap as fg


def price(sites, charges):
    q = np.zeros(450, int)
    q[list(sites)] = charges
    return int(np.sum((-3 + np.cumsum(q)[4:449]) ** 2))


def test_layouts_and_rung_window():
    # Solve for the right site using every x,y. The other two orders
    # attain their closest prices at the simple packed corners below.
    assert price((4, 61, 118), (1, 1, -3)) == 5601 - 20
    assert price((335, 392, 449), (-3, 1, 1)) == 5601 + 855
    x, y = np.triu_indices(446, k=57)
    x, y = x + 4, y + 4
    for p in (4, -3):
        want = []
        for d in range(p - 2, p + 3):
            a = d - 5 * (x - 221) + 21 * (y - 221)
            z = a // 9 + 221
            ok = (a % 9 == 0) & (z <= 449) & (z >= y + 57)
            want.append(np.column_stack([x[ok], y[ok], z[ok]]))
        for w in (0, 1, 2):
            got = fg.layouts(p, w)
            assert set(map(tuple, got)) == set(
                map(tuple, np.vstack(want[2 - w : 3 + w]))
            )
            for sites in got[::103]:
                assert abs(price(sites, (1, -3, 1)) - 5601 - p) <= w


def test_launch_in_both_colour_sectors():
    record = json.loads(fg.OUT.read_text())
    _, slots, _ = fg.launch.work_order.chart()
    assert list(np.flatnonzero(slots[4:449] == 6) + 4) == [45]
    # Include interacting and rearranged histories. Neither end can be hit.
    pos, r, phase, layers = flight.prepare(210, 232, slots)
    for sites, bill in [(fg.launch.CLOSE, 5605), (fg.launch.SHIFT, 5598)]:
        i = np.flatnonzero((pos == sites).all(axis=1))[1]
        assert price(sites, (1, -3, 1)) == r[i] + 5601 == bill
        v = np.zeros((len(pos), 4), complex)
        v[i, [0, 3]] = 1
        for layer in layers:
            flight.visit(v, phase, layer)
        overlap = np.exp(7j * r[i] / 108) * v[i, [0, 3]]
        assert min(abs(overlap)) > 0.25158
        assert max(abs((fg.Z * overlap).real - record["touch_score"])) < 1e-10


def direct_column(slots, rate, site):
    vec = np.zeros(446, complex)
    vec[site - 4] = 1
    potential = rate * (np.arange(4, 450) - 221) / 108
    for t in range(7):
        after = np.exp(-1j * potential) * vec
        for j in np.flatnonzero(slots[4:449] == t):
            pair = slice(j, j + 2)
            if np.any(vec[pair]):
                h = np.diag(potential[pair]) + np.pi / 4 * np.array([[1, -1], [-1, 1]])
                after[pair] = expm(-1j * h) @ vec[pair]
        vec = after
    return vec


def test_just_outside_window_and_receipt():
    run = fg.read()
    saved = json.loads(fg.OUT.read_text())
    _, slots, _ = fg.launch.work_order.chart()
    for p in (5605, 5598):
        alt = run[str(p)]["wider"]
        sites = np.array(alt["sites"])
        assert np.all(np.diff(sites, axis=1) >= 57)
        assert not np.isin(sites, [45, 46]).any()
        assert [price(s, (1, -3, 1)) for s in sites] == [p - 3, p + 2]
        assert 2 * (p - 3) + 3 * (p + 2) == 5 * p
        u = np.full((2, 2), np.exp(7j * (p - 5601) / 108))
        for q, x in zip((5, -21, 9), sites.T, strict=True):
            u *= np.column_stack([direct_column(slots, q, i)[x - 4] for i in x])
        for sign, name in [(1, "score"), (-1, "reversed_score")]:
            v = np.sqrt([0.4, 0.6]) * [1, sign * (3 - 4j) / 5]
            actual = ((-4 + 3j) * np.vdot(v, u @ v) / 5).real
            assert abs(actual - alt[name]) < 1e-10
            assert abs(actual - saved[str(p)]["wider"][name]) < 1e-10
            del saved[str(p)]["wider"][name]
        assert alt["reversed_score"] < 0 < run["touch_score"] < alt["score"]
        del alt["score"], alt["reversed_score"]
    assert saved == run

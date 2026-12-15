"""Verify wall subsidies independently of the floating solver and check the release."""

from itertools import combinations
import json
import numpy as np

from . import release_gap as r


def test_wall_integers():
    wall = r.wall()
    bulk, positions, _ = r.s.exact_data()
    z = np.vstack((wall, 16 * bulk)).astype(object)
    assert (z > 0).all()
    lookup = {(*map(int, x - x[-1]), i % 4): i for i, x in enumerate(positions)}
    for shape, i in lookup.items():
        y = shape[:4]
        lower = shape[-1]
        electric = sum(
            (sum(a <= p for a in y) - 4 * (y[lower] <= p)) ** 2 for p in range(y[0], 0)
        )
        # Generate neighbouring rows from physical occupancy and the end coordinate.
        positive = sum(
            x + 1 == b and lower not in (k, k + 1)
            for k, (x, b) in enumerate(zip(y, y[1:]))
        )
        hops = []
        for k in range(4):
            for step in [-1, 1]:
                if y[k] + step in y:
                    if k == lower:
                        hops.append((lookup[(*y, lower + step)], 0))
                    continue
                x = list(y)
                x[k] += step
                if x[-1] - x[0] > 24:
                    continue
                hops.append((lookup[(*(a - x[-1] for a in x), lower)], -x[-1]))
        for d, v in enumerate(z[:, i]):
            weight = 2 * positive * v
            for j, dx in hops:
                if d + dx >= 0:
                    weight += v - z[min(r.DEPTH, d + dx), j]
            bill = electric * r.e.F * v + weight * r.e.G
            required = 188294 + (r.REBATE + [0])[d]
            if d == 0:
                required += r.BONUS
                if lower != 3:
                    bill += r.e.G // 3 * v
            assert bill >= 108 * required * v
    assert 25 * 10**6 > 108 * (188294 + max(r.REBATE) + r.BONUS)


def test_anchor_and_coverage():
    assert r.REBATE == sorted(r.REBATE, reverse=True)
    for m in range(3, 34):
        u = r.anchor(m)
        table = dict(zip(combinations(range(1, m + 1), 3), map(int, u), strict=True))
        for x, v in table.items():
            cost = (
                r.e.F * v * sum((3 - sum(a <= p for a in x)) ** 2 for p in range(x[-1]))
            )
            kinetic = 6 * v
            for i in range(3):
                for shift in [-1, 1]:
                    other = list(x)
                    other[i] += shift
                    kinetic -= table.get(tuple(other), 0)
            cost += kinetic * r.e.G
            if x[-1] == m:
                cost -= 2 * r.e.G // 3 * v
            for d in range(m - 2):
                assert cost >= 108 * (405522 - (r.REBATE + [0] * 34)[d]) * v


def bounds(h):
    a, b, c, d = h
    centre = (a + b) / 2
    spread = np.linalg.norm([a - centre, c - centre, d - centre])
    return centre - spread, centre + spread


def test_prices_on_two_lines():
    src = json.loads(r.n.OUT.read_bytes())
    got = r.report()
    saved = json.loads(r.OUT.read_bytes())
    for side in "NP":
        g, _ = r.n.pair.t.f.panel(side)
        for j in (0, 1, 3, 4):
            np.testing.assert_allclose(g.signs[j] @ g.det, -g.det, atol=1e-12, rtol=0)
        assert abs(np.linalg.norm(g.det) - 1) < 1e-12
        trial = got["records"][side]
        for raw, expected in zip(trial, saved["records"][side], strict=True):
            for k in raw:
                assert abs(np.array(raw[k]) - np.array(expected[k])).max() <= 5
        # The earlier 11-site reading removes one more prefix square than
        # this 12-site reading. Its E,F,G visits are electric waits here.
        old = src[side]["free"]
        for t in [0, 1]:
            e = old[-1 if t else 0]["electric"]
            assert (
                max(
                    abs(
                        (np.array(trial[t]["electric"]) - e) / r.n.UNIT
                        - int(side == "P") / 6
                    )
                )
                < 1e-10
            )
            assert bounds(np.array(trial[t]["guard"]) / r.n.UNIT)[0] > 0.749
            assert bounds(np.array(trial[t]["triples"]) / r.n.UNIT)[1] < 0.031
        for i, x in old[0]["odd"].items():
            assert max(abs(np.array(x) - trial[0]["odd"][int(i) - 444])) < 5
        h = [
            (np.array(q["electric"]) + np.pi / 14 * np.sum(q["odd"], axis=0)) / r.n.UNIT
            for q in trial
        ]
        a, b = bounds(h[1] - h[0])
        if side == "N":
            assert 0.0628 < a < b < 0.0723 and bounds(h[1])[0] > 0.6372
        else:
            assert 0.0459 < a < b < 0.0545 and bounds(h[1])[0] > 0.8109
    del got["records"], saved["records"]
    assert got == saved

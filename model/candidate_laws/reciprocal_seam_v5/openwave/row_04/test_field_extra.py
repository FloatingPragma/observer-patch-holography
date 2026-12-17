"""Test address-free localization, sharp guards, charge rates and local copying."""

from collections import Counter
from itertools import pairwise, product
from math import hypot, pi, sin

import numpy as np

from . import field_extra as f


def test_registration_and_public_locator():
    rows = f.registration()
    ball = f.a.ball(lambda x: f.a.links(rows[x]), 1118, 2)
    world = f.a.ldc(rows)
    # Any origin with first count <= 2 at observer 0 is in this entire ball.
    code = {
        (t[0], p[0], load): k - f.a.BASE
        for k, load, t, p, _ in world["rows"]
        if t[0] <= 2
    }
    assert set(code.values()) == set(ball)
    assert (
        tuple(code[x] for x in [(2, 0, 2), (1, 0, 1), (0, 3, 2), (1, 1, 1)]) == f.PATH
    )
    assert len(world["views"]) == 28
    for i, view in enumerate(world["views"]):
        # The inverse in ldc recovers observer 0's count from each such pair.
        positions = {
            (t[i % 7], tuple(view[k])) for k, _, t, _, _ in world["rows"] if t[0] <= 2
        }
        assert len(positions) == len(ball) == 9
        p = np.array([view[f.a.BASE + x] for x in f.PATH])
        a, b, c = np.diff(p, axis=0)
        assert abs(int(np.cross(a, b) @ c)) == (8, 12)[i // 7 % 2]
    # A position by itself is not a unique home in the ordinary chart.
    view = world["views"][0]
    assert view[f.a.BASE + 785] == view[f.a.BASE + 1104]
    assert {
        k - f.a.BASE: t[0]
        for k, _, t, _, _ in world["rows"]
        if k - f.a.BASE in (785, 1104)
    } == {785: 2, 1104: 3}


def test_sharp_guard_and_archived_refusal():
    rows = f.registration()
    assert len(f.preceding(rows)) == 41
    assert len({z for _, x, y in f.preceding(rows) for z in (x, y)}) == 38
    assert tuple(bytes.fromhex(rows[z][3])[1] for z in f.PATH) == (2, 1, 2, 1)
    assert tuple(rows[z][4] for z in (787, 1106, 1113, 1119)) == (1, 5, 4, 2)
    contacts = {
        (d, min(x, y), max(x, y))
        for x in f.PATH
        for y, d in f.a.links(rows[x]).items()
        if d
    }
    inside = [(d, x, y) for d, x, y in sorted(contacts) if x in f.PATH and y in f.PATH]
    assert [t for t, _, _ in inside] == [8, 15, 19]
    assert [(x, y) for _, x, y in inside] == list(pairwise(f.PATH))
    assert {x for _, i, j in contacts for x in (i, j)} - set(f.PATH) == set(f.WALL)
    assert f.acceptance(rows) == f.Fraction(205, 262144)
    for a, b in product(range(7), repeat=2):
        expected = (f.dynamics.LOADS[a] + f.dynamics.LOADS[b]) / 2
        terms = f.dynamics.write(a, b)
        assert abs(sum(abs(t.amplitude) ** 2 for t in terms) - 1) < 1e-14
        assert all(abs(f.dynamics.LOADS[t.left] - expected) <= 0.5 for t in terms)
        assert (
            abs(
                sum(abs(t.amplitude) ** 2 * f.dynamics.LOADS[t.left] for t in terms)
                - expected
            )
            < 1e-14
        )


def test_sharp_words_with_and_without_incoming_guard():
    """Independent stock and link marginal. Each write has 1, 2 or 4 equal weights."""
    rows = f.registration()
    edges = f.preceding(rows)
    last = {h: i for i, (_, x, y) in enumerate(edges) for h in (x, y)}
    loads = f.dynamics.LOADS
    assert all(loads[rows[h][4]] == bytes.fromhex(rows[h][3])[0] for h in last)
    states = {((), (), True): 1}
    for i, (_, x, y) in enumerate(edges):
        after = Counter()
        for (labels, fields, passed), n in states.items():
            live = dict(labels)
            a, b = live.get(x, rows[x][4]), live.get(y, rows[y][4])
            if (x, y) == (1106, 1118):
                passed = (loads[a], loads[b]) == (1, 1)
            terms = f.dynamics.write(a, b, 0)
            for term in terms:
                weight = 4 // len(terms)
                assert abs(4 * abs(term.amplitude) ** 2 - weight) < 1e-14
                word = live | {x: term.left, y: term.right}
                for h in (x, y):
                    if i != last[h]:
                        continue
                    if h in f.PATH + f.WALL and loads[word[h]] != 1 + (h in f.WALL):
                        break
                    if h not in f.PATH:
                        del word[h]
                else:
                    e = fields + ((term.flux,) if (x, y) in pairwise(f.PATH) else ())
                    after[tuple(sorted(word.items())), e, passed] += n * weight
        states = after
    found = {}
    for (labels, fields, passed), n in states.items():
        assert fields == (0, 0, 0)
        assert tuple(dict(labels)) == f.PATH
        found[passed, tuple(dict(labels).values())] = f.Fraction(n, 4 ** len(edges))
    assert found == {
        (True, (1, 5, 4, 2)): f.Fraction(205, 262144),
        (False, (1, 4, 5, 2)): f.Fraction(123, 524288),
        (False, (1, 4, 4, 2)): f.Fraction(123, 524288),
        (False, (5, 4, 4, 2)): f.Fraction(205, 2097152),
    }


def test_first_released_distribution_and_single_local_copy():
    def hop(j):
        g = pi / 4
        w = hypot(g, j * j / 216)
        return (g * sin(w) / w) ** 2

    a, b = hop(4), hop(3)
    target = [a, (1 - a) * (1 - b), (1 - a) * b * (1 - a), (1 - a) * b * a]
    for x, y in product((1, 2, 3), repeat=2):
        first, second, copied = f.release(x, y)
        np.testing.assert_allclose(first, target, rtol=0, atol=2e-14)
        assert min(first) > 0.1249
        assert abs(second[0] - 0.59510904324169) < 1e-12
        assert abs(copied[0] - 0.37504531786358) < 1e-12
        assert second[0] - copied[0] > 0.22

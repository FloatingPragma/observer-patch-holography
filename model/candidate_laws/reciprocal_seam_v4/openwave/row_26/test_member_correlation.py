"""Compare an independent propagation of lower counts to the full Sector."""

from fractions import Fraction as F
from itertools import permutations
import json
from math import hypot, pi, sin

import numpy as np

from . import member_correlation as m


def test_readings():
    receipt = json.loads(m.OUT.read_bytes())
    actual = m.results(receipt["inputs"])
    assert actual == receipt
    assert actual["counts"] == dict(
        unlike=103742, equal_strict_first=30500, product=567, open=23, rings=4698
    )
    assert actual["correlated"] == 134242
    unlike, late, early = [actual["readings"][str(g)] for g in m.SAMPLES]
    for f in ("0", "-1"):
        assert (
            unlike[f]["bridge_changes"][0] > 0.249
            and unlike[f]["bridge_changes"][1] == 0
        )
        assert min(late[f]["bridge_changes"]) > 0.249
        assert max(early[f]["bridge_changes"]) == 0
        assert early[f]["return_all"] == late[f]["return_all"]


def test_bounds():
    assert (F(22, 7) / 4) ** 2 + F(1, 8) ** 2 < F(64, 100)
    assert (F(31415, 10000) / 4 * (1 - F(64, 600))) ** 2 > F(49, 100)
    assert F(49, 100) ** 2 / 32 > F(75, 10000)
    assert F(49, 100) / 16 > F(306, 10000)


def walk(s):
    prob = {s.initial: 1.0}
    for (a, b), e in zip(s.edges, s.fluxes[0], strict=True):
        new = {}
        for word, p in prob.items():
            if word[a] == word[b]:
                assert word not in new
                new[word] = p
                continue
            d = ((e + 3 * (word[a] - word[b])) ** 2 - e**2) / 216
            h = hypot(pi / 4, d)
            q = (pi / 4 * sin(h) / h) ** 2
            assert 0.49 < q <= 0.5
            moved = list(word)
            moved[a], moved[b] = word[b], word[a]
            assert word not in new and tuple(moved) not in new
            new[word], new[tuple(moved)] = p * (1 - q), p * q
        prob = new
    return prob


def test_unique_walk():
    for x in json.loads(m.OUT.read_bytes())["inputs"]["examples"]:
        for f in (0, -1):
            s = m.guide(x, f)
            prob = walk(s)
            np.testing.assert_allclose(
                [prob.get(w, 0) for w in s.words],
                abs(s.evolve(len(s.layers))) ** 2,
                atol=2e-14,
                rtol=0,
            )


def test_fork_no_prescribed_quiet_order():
    # Protect one strict partner while the two quiet links share a home.
    labels = dict(enumerate([5, 4] * 3))
    strict = ((0, 1), (2, 3), (4, 5))
    for order in permutations(strict + ((0, 2), (0, 4))):
        s = m.Sector(order, labels, [0] * 5)
        p = abs(s.evolve(len(s.layers))) ** 2
        w = (np.array(s.words) == 5).astype(int)
        changed = (w[:, 2] + w[:, 3] != 1) | (w[:, 4] + w[:, 5] != 1)
        early = all(
            order.index(edge) < min(order.index(strict[0]), order.index(strict[j]))
            for j, edge in enumerate(((0, 2), (0, 4)), 1)
        )
        assert p @ changed < 1e-20 if early else p @ changed > 0.0075

"""Check the registered controller as written, summing every positive branch."""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
import json
from itertools import product
from math import log, sqrt

from .. import play, law
from . import dial
from .service import SIGNS, INPUT


def exact(arm):
    # Intern equal residual question trees. The number of leaves before
    # sharing is large because each parity correction has many inputs.
    table = {}
    decisions = []

    def intern(indices, choices):
        if not indices:
            key = (-1, choices[0], None)
        else:
            mid = len(choices) // 2
            key = (
                indices[0],
                intern(indices[1:], choices[:mid]),
                intern(indices[1:], choices[mid:]),
            )
        if key not in table:
            table[key] = len(decisions)
            decisions.append(key)
        return table[key]

    def advance(i, j, s):
        index, a, b = decisions[j]
        assert index == -1 or index >= i
        return (a if s < 0 else b) if index == i else j

    @lru_cache(maxsize=None)
    def step(state, q):
        current = dict(state)
        axis = q[play.selected(q)[0]]
        m = law.dot(play.vector(current, q), axis)
        assert abs(m) <= 1
        return [
            (s, Q(1 + s * m, 2), tuple(play.after(current, q, s).items()))
            for s in SIGNS
            if s * m != -1
        ]

    plan = play.register(INPUT, dial.programme(*arm))
    for indices, _ in plan[-2:]:
        assert set(indices).isdisjoint((*dial.OPENINGS, 27, 28))
    assert all(tuple(sorted(indices)) == indices for indices, _ in plan)
    roots = tuple(intern(*entry) for entry in plan)
    dist = {(tuple(play.initial(INPUT).items()), roots, (), ()): 1}
    for i in range(len(plan)):
        new = defaultdict(Q)
        for (state, pending, triggers, bits), w in dist.items():
            first, q, _ = decisions[pending[0]]
            assert first == -1
            for sign, p, out in step(state, q):
                rest = tuple(advance(i, j, sign) for j in pending[1:])
                t = triggers + (sign,) if i in dial.OPENINGS else triggers
                b = bits + (sign,) if i >= 29 else bits
                new[out, rest, t, b] += p * w
        dist = new
    result = defaultdict(Q)
    for (_, rest, t, b), p in dist.items():
        assert not rest
        result[t, dial.decode(*b)] += p
    return result


def test_complete_controller():
    assert {dial.decode(a, b) for a, b in product(SIGNS, repeat=2)} == set(range(4))
    for arm in dial.ARMS:
        fast, slow = arm
        dist = exact(arm)
        assert sum(dist.values()) == 1
        for t in product(SIGNS, repeat=3):
            n = t.count(1)
            assert sum(dist[t, k] for k in range(4)) == Q(1, 8)
            assert dist[t, n] == Q(1, 8 * 2 ** sum(arm))
            if fast and slow:
                assert all(dist[t, k] == Q(1, 32) for k in range(4))


def test_observed_reads():
    records = json.loads(dial.FILE.read_text())
    assert set(records) == {"20", "80"}
    for record in records.values():
        for arm, table in zip(dial.ARMS, record["counts"], strict=True):
            assert len(table) == 4 and all(len(r) == 4 for r in table)
            assert sum(map(sum, table)) == 512
            correct = sum(row[i] for i, row in enumerate(table))
            assert abs(correct / 512 - 1 / 2 ** sum(arm)) <= sqrt(log(1600) / 1024)
            if any(arm):
                assert correct < 512
            else:
                assert correct == 512 and all(sum(row) > 0 for row in table)

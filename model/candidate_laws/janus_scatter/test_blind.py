"""Janus Scatter sign triples. Finite tests of the hidden contact obstruction."""

from collections import Counter
from itertools import product

from ..janus import network
from . import reader


def _ring(near, h, k):
    """Directed contacts on the positive-turn face from outgoing slot k."""
    start = h, k
    contacts = []
    while True:
        assert len(contacts) < 6
        contacts.append(3*h+k)
        j = near[h][k]
        h, k = j, (near[j].index(h)+1) % 3
        if (h, k) == start:
            return tuple(contacts)


def witness(near, h, j):
    """Negative opening y slots, numbered 3*home+slot. Both hidden signs are +."""
    a = _ring(near, h, (near[h].index(j)-1) % 3)
    b = _ring(near, j, (near[j].index(h)-1) % 3)
    assert len({k//3 for k in a+b}) == len(a+b)
    return tuple(sorted(a+b))


def test_every_hidden_contact():
    for level in (0, 1):
        near = network.levels()[level][0].across.tolist()
        edges = reader.wiring(near)
        for h, row in enumerate(near):
            for i, j in enumerate(row):
                k = near[j].index(h)
                marks = witness(near, h, j)
                assert 3*h+i not in marks and 3*j+k not in marks
                assert witness(near, j, h) == marks
                for a, b in product((-1, 1), repeat=2):
                    sent = [[1, 1, 1] for _ in near]
                    for slot in marks:
                        sent[slot//3][slot % 3] = -1
                    sent[h][i], sent[j][k] = a, b
                    arrived = reader.cross(sent, edges)
                    sent[h][i], sent[j][k] = b, a
                    after = [reader.permute(u) for u in arrived]
                    assert after == list(map(tuple, sent))
                    # An extra negative on h -> j escapes by j's other
                    # contact under a fixed turn, even on this background.
                    if a < 0:
                        e = (k+1) % 3
                        assert near[j][e] not in (h, j)
                        assert reader.permute(arrived[j], fixed=True)[e] != after[j][e]


def test_minimum_cover():
    independent = {1, 2, 7, 9, 10, 12, 17, 18}
    for level in (0, 1):
        near = network.levels()[level][0].across.tolist()
        rings = {frozenset(_ring(near, h, k)) for h in range(len(near)) for k in range(3)}
        pentagons = [ring for ring in rings if len(ring) == 5]
        uses = Counter(tuple(sorted((e//3, near[e//3][e % 3])))
                       for ring in pentagons for e in ring)
        assert len(pentagons) == 12 and max(uses.values()) == 2-level
        if level:
            independent = {4*h+k for h in range(20)
                           for k in (range(3) if h in independent else (3,))}
        assert all(independent.isdisjoint(near[h]) for h in independent)
        assert len(near)-len(independent) == (12, 44)[level]
    for u in product((-1, 1), repeat=3):
        assert reader.permute(reader.permute(u), inverse=True) == u

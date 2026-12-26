"""Exhaustive fragment checks and late incoming panels from settled journals."""

from collections import defaultdict
from itertools import product

import pytest

from ..janus import network
from . import law, panels


TRIPLES = tuple(product((-1, 1), repeat=3))
TETRA = ((1, 2, 3), (2, 0, 3), (3, 0, 1), (0, 2, 1))


def advance(near, frame, fixed):
    """Send each sign to its actual destination, independently of the reader."""
    incoming = [[None]*3 for _ in near]
    for i, row in enumerate(frame):
        shift = 1 if fixed or sum(row) > 0 else -1
        for k, sign in enumerate(row):
            j = near[i][(k+shift) % 3]
            incoming[j][near[j].index(i)] = sign
    return tuple(map(tuple, incoming))


def test_blind_contact():
    for k, left, right in product(range(3), (-1, 1), (-1, 1)):
        outputs = []
        for hidden in (-1, 1):
            u = [hidden]*3
            u[(k+1) % 3], u[(k-1) % 3] = left, right
            v = panels.permute(u)
            outputs.append((v[(k+1) % 3], v[(k-1) % 3]))
            if (left, right) == (-1, 1):
                assert v[k] == hidden
        assert (outputs[0] == outputs[1]) == ((left, right) == (-1, 1))


@pytest.mark.parametrize("fixed", [False, True])
def test_exhaustive_hidden_edge(fixed):
    # Finite decoder fixture. Try all 2^12 initial frames with a single
    # hidden edge and compare the entire list, including any ambiguity.
    cases = defaultdict(list)
    for initial in product(TRIPLES, repeat=4):
        frame = initial
        history = [frame[:2]]
        for _ in range(3):
            frame = advance(TETRA, frame, fixed)
            history.append(frame[:2])
            cases[tuple(history)].append(initial)
    sizes = defaultdict(set)
    for history, expected in cases.items():
        panel = dict(enumerate(zip(*history, strict=True)))
        candidates = list(panels.recover(TETRA, panel, fixed))
        assert sorted(candidates) == sorted(expected)
        sizes[len(history)].add(len(candidates))
    assert sizes[2] == {4}
    assert sizes[3] == ({1} if fixed else {1, 2, 4})


@pytest.mark.parametrize("level,edges", [(0, 3), (1, 6)])
def test_late_incoming_panels(level, edges):
    near = network.levels()[level][0].across.tolist()
    books = law.settle(level, 32, order=2)
    groups = panels.groups(len(near))
    assert sorted(groups[0] + groups[1]) == list(range(len(near)))
    # Only the three last incoming frames. Never use an author's own
    # service word as that author's incoming triple.
    history = []
    for i, book in enumerate(books):
        history.append(tuple(tuple(law.read(word)[near[j].index(i)] for j, word in entry.received)
                             for entry in book[-3:]))
    frames = tuple(zip(*history, strict=True))
    for group in groups:
        assert len(group) == len(near)//2 and tuple(sorted(group)) == group
        degree = [sum(j in group for j in near[h]) for h in group]
        assert max(degree) == 1 and sum(degree) == 2*edges
        short = {h: history[h][:2] for h in group}
        assert sum(1 for _ in panels.recover(near, short)) == 4**edges
        panel = {h: history[h] for h in group}
        candidates = list(panels.recover(near, panel))
        assert frames[0] in candidates and len(set(candidates)) == len(candidates)
        for first in candidates:
            frame = first
            for expected in frames:
                assert all(frame[h] == expected[h] for h in group)
                frame = advance(near, frame, False)


def test_isolated_and_fully_observed_windows():
    triple = (1, 1, 1)
    panel = {i: (triple,)*3 for i in range(4)}
    for n in (4, 3):
        assert list(panels.recover(TETRA, panel)) == [(triple,)*4]
        panel.pop(n-1)
    # A panel-to-panel reading is inconsistent with its known sender.
    panel[0] = triple, (-1, 1, 1), triple
    assert not list(panels.recover(TETRA, panel))
    # The unseen sender cannot produce this interior result either.
    for n in (2, 3):
        seen = {i: (triple,)*3 for i in range(n)}
        seen[0] = triple, triple, (1, 1, -1)
        assert not list(panels.recover(TETRA, seen))


def test_reject_bad_inputs():
    valid = [(1, 1, 1)]*2
    with pytest.raises(ValueError):
        panels.groups(21)
    for panel in ({}, {0: valid}, {0: valid, 1: valid, 4: valid},
                  {0: [], 1: []}, {0: valid, 1: valid[:1]},
                  {0: valid, 1: [(1, -1)]*2}, {0: valid, 1: [(1, 1, 0)]*2}):
        with pytest.raises(ValueError):
            list(panels.recover(TETRA, panel))
    with pytest.raises(ValueError):
        list(panels.recover(((1, 1, 3), *TETRA[1:]), {0: valid, 1: valid}))

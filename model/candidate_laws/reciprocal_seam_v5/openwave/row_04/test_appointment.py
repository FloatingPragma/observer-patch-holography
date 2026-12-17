"""Verify the two refusal codes against the native sibling rule and fresh preparations."""

from collections import Counter
from fractions import Fraction as F

import numpy as np

from . import appointment as a
from . import strict_component as c


def test_shot_zero_and_held_sibling_calibration():
    board, _, inbox = a.panel()
    graph, back = board["neighbors"], board["reverse"]
    rows = board["primary_rows"]
    edges = []
    for i, j in enumerate((3, 3, 3, 0)):
        s = int(rows[i, 23])
        t = back[i, s]
        assert graph[i, s] == j and graph[j, t] == i and back[j, t] == s
        if c.panel.ranks(bytes(rows[i]))[s]:
            edges.append((i, j))
    assert edges == [(1, 3), (2, 3)]
    assert a.m.gates(board, edges) == [(3, 4), (3, 1), (3, 7), (0, 4)]
    mouths = board["mouths"]
    frames = a.spheres.detector.table()["frame"]
    assert [
        frames[(*sorted(mouths[i]), mouths[i, s])] for i, s in ((1, 1), (3, 0))
    ] == [8, 14]
    assert rows[:, 22].tolist() == [4, 11, 2, 9] and inbox == [255] * 3
    homes, route, edges = c.read()
    assert c.archived(homes, route, edges) == (1, 4, (6, 5, 2, 6))
    meter = np.frombuffer(bytes.fromhex(homes[route[3]]["electric"]), "i1")
    assert meter[[0, 1, 7, 3, 4]].tolist() == [0, 4, -128, -128, -128]


def test_terminal_decisions_and_incoming_control():
    board, weights, _ = a.panel()
    outcomes = Counter()
    for word, mass in weights.items():
        ready = tuple(map(a.m.load, word)) == (2, 1, 1, 2)
        for tag in (4, 5):
            for original in range(1, 6):
                x, y, (slot, pulse, restored) = a.readings(board, word, tag, original)
                assert ((x, y) == (11, 9)) == (y == 9 and slot == -128) == ready
                if y == 9 and not ready:
                    assert slot == restored == 0
                    assert pulse == c.law.Q[tag] - c.law.Q[original]
        outcomes[x, y, slot] += mass
    assert outcomes == {
        (2, 10, -128): F(1, 2),
        (1, 2, 0): F(1, 8),
        (1, 9, 0): F(1, 8),
        (11, 2, -128): F(1, 8),
        (11, 9, -128): F(1, 8),
    }
    # Active booking but no electric contrast. Receipt presence matters.
    assert a.readings(board, (5, 5, 3, 2), 4, 4) == (1, 9, [0, 0, 0])

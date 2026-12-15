"""Independent checks of the spacing detector and its sharp local transfers."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import CHARGE_THIRDS as CHARGE, Sector
from . import packed_range as r
from .neutral_reach import chart


def test_calibration_and_bounds():
    data = json.loads(r.OUT.read_bytes())
    assert r.read() == data
    holders, slots = chart()
    assert (holders[0], holders[-1], len(holders)) == (1557807085, 1557806862, 456)
    assert max(slots) == 7 and min(slots) == 1 and np.all(np.diff(slots))
    # A relative displacement cannot alias by the reported modulus.
    assert 2 * max(slots) < data["modulus"]
    b = r.STAY**2
    assert max(r.translated(2)) == b
    assert (1 + b**2) / 2 < Q(".5321") and b**2 < Q(".0641")
    assert r.flanks() < Q(".6288")
    for side, c, cap in [("N", Q(".65"), Q(".950")), ("P", Q(".63"), Q(".956"))]:
        residual = 2 * (cap - Q(".0001")) - 1 - b * c
        assert residual > 0 and residual**2 > (1 - b**2) * (1 - c**2)
        assert data[side]["readable_without_change_upper"] < r.UNIT / 2


def test_native_edge_orbits():
    # Exhaust each order of the input charges, including the extremes.
    jumps = set()
    checked = set()
    for k, weak in ((0, (4, 5, 5)), (-3, (4, 4, 5))):
        for ix in combinations(range(9), 3):
            for order in set(permutations(weak)):
                word = [1] * 9
                for j, val in zip(ix, order, strict=True):
                    word[j] = val
                before = k
                for label in word:
                    e = before + CHARGE[label]
                    jumps.add(abs(e**2 - before**2))
                    if (e, label) not in checked:
                        s = Sector([(0, 1)], {0: label, 1: 0}, [e])
                        stay, move = abs(s.evolve(1)) ** 2
                        assert stay < float(r.STAY) and move <= 0.5 + 1e-14
                        checked.add((e, label))
                    before = e
    assert sorted(jumps) == r.gate()


def test_native_translation_and_hold():
    # Nine identical uppers isolate the occupancy gate. The ordering
    # permits a translation by one, with no measurement of its position.
    order = (2, 1, 0, 6, 5, 4, 10, 9, 8, 3, 7)
    body = (4, 4, 4, 0) * 3
    s = Sector([(j, j + 1) for j in order], dict(enumerate(body)), [0] * len(order))
    groups = defaultdict(list)
    for i, w in enumerate(s.words):
        d = np.diff(np.flatnonzero(w))
        if min(d[2], d[5]) >= 2:
            groups[tuple(d % 15)].append(i)
    live = np.eye(len(s.words))
    for layer in s.layers:
        live = expm(-1j * s._generator(layer)) @ live
    for ids in groups.values():
        assert np.linalg.norm(live[np.ix_(ids, ids)], 2) < float(r.STAY**2)
    a, b = groups[(1, 1, 2, 1, 1, 2, 1, 1)]
    assert max(abs(live[a, b]), abs(live[b, a])) > 0.01
    # Hold every exchange while retaining the electric waits.
    assert np.all(s.electric == 0)
    assert np.linalg.norm(expm(-1j * s._generator([]))[[a, b]][:, [a, b]], 2) == 1


def test_coarse_detector():
    # Five central occupied ranks on a 15-site control with the original
    # priorities and uniform positive charge. Leave the middle rank free.
    _, slots = chart()
    n = 15
    words = np.array(list(combinations(range(n), 5)))
    codes = np.sum(1 << words, axis=1)
    lookup = {c: k for k, c in enumerate(codes)}
    groups = defaultdict(list)
    for i, (a, b, _, c, d) in enumerate(words):
        if min(b - a, d - c) >= 4:
            groups[(b - a, c - b, d - c)].append(i)
    ids = [i for g in groups.values() for i in g]
    # Open exterior with electric cut -3 at the left end.
    cut = np.cumsum((codes[:, None] >> np.arange(n - 1)) & 1, axis=1) - 3
    wait = np.exp(-1j * (cut**2).sum(1) / 108)
    for origin in (0, 2, 4, 6):
        u = np.zeros((len(words), len(ids)), complex)
        u[ids, np.arange(len(ids))] = 1
        previous = -1
        times = (slots[: n - 1] - origin - 1) % 7
        for k in np.argsort(times):
            if times[k] > previous:
                u *= wait[:, None] ** (times[k] - previous)
                previous = times[k]
            occupied = (codes >> k) & 3
            for count in range(5):
                left = np.flatnonzero(
                    (occupied == 1) & ((words < k).sum(axis=1) == count)
                )
                if len(left) == 0:
                    continue
                right = [lookup[codes[j] + (1 << k)] for j in left]
                edge = Sector([(0, 1)], {0: 1, 1: 0}, [count - 2])
                # Remove the one active link's electric price from the
                # common wait and reinsert it in the two-site unitary.
                phase = np.exp(1j * edge.electric)
                turn = expm(-1j * edge._generator([0])) * phase[None, :]
                u[left], u[right] = (
                    turn[0, 0] * u[left] + turn[0, 1] * u[right],
                    turn[1, 0] * u[left] + turn[1, 1] * u[right],
                )
        u *= wait[:, None] ** (6 - previous)
        for g in groups.values():
            block = u[g][:, [ids.index(j) for j in g]]
            majorant = (abs(block) + abs(block.T)) / 2
            assert np.linalg.eigvalsh(majorant)[-1] < r.flanks()

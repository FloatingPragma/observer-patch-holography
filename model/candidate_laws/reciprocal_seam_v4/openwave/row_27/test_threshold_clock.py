"""Exact endpoint checks, held pair, sensitivity to discarding misses."""

from fractions import Fraction as F
import json
from itertools import permutations

import pytest

from . import threshold_clock as c


def test_replay_and_held_pair():
    assert c.read() == json.loads(c.OUT.read_bytes())
    d, last = c.panel()
    # Set aside both directions of 5 ↔ 0, recover independently through B and N.
    for d in [d, list(zip(*d))]:
        for j in (1, 2, 3):
            assert d[4][0] - d[4][5] == d[5][j] + d[j][0] == d[5][0] == 3727
            assert d[5][j] <= last[j] and d[5][0] <= last[0]
    # Check counts by summing available descendants, not just one home.
    expected = json.loads(c.PANEL.read_bytes())["record_order"]["ancestor_pairs"]
    for i, j in permutations(range(7), 2):
        assert (
            sum(max(0, last[j] - d[i][j] - n + 1) for n in range(last[i] + 1))
            == expected[i][j]
        )


def test_sharp_limits_and_strictness():
    D, L = c.panel()
    n, m = c.N, c.M
    assert -F(1, n + 1) < c.LOW < 0 < c.HIGH < F(1, n)
    assert (m - 1) * c.HIGH == 1 + F(m - n - 1, n + 1)
    assert (n + 1) * c.LOW == -1 - ((m + 1) * c.LOW + 1) / m
    for sign, bound in [(-1, c.LOW), (1, c.HIGH)]:
        edge = c.witness(D, sign)
        assert edge[0][4] == 1 + bound
        c.audit(D, L, edge, True)
        with pytest.raises(AssertionError):
            c.audit(D, L, edge)
        for f in (F(0), F(1, 2), F(999999999, 10**9)):
            c.audit(D, L, c.witness(D, sign, f))


def test_missing_causal_relations_are_essential():
    D, L = c.panel()
    rate = [F(1)] * 7
    rate[4] += F(1, 6400)
    start = [0] * 7
    start[4] = -F(4, 5)
    assert rate[4] - 1 > c.HIGH
    # Every positive comparison holds with all distinct distances one tenth.
    # The extra causal relations invalidate the readout of rates from misses.
    d = [[F(i != j, 10) for j in range(7)] for i in range(7)]
    for i, j in permutations(range(7), 2):
        for n in (0, min(L[i], L[j] - D[i][j])):
            assert (
                start[j] - start[i] + rate[j] * (n + D[i][j]) - rate[i] * n >= d[i][j]
            )
    with pytest.raises(AssertionError):
        c.audit(D, L, (rate, start, d))

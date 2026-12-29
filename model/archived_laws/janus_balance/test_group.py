"""Separate a grouped answer from a hidden finer choice on the same table."""

from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import pytest
from scipy.stats import beta

from ..janus import network
from . import group, group_paths as paths, group_trial as trial, relation, relation_trial
from .exact import Q, ROOT


def test_reversible_load():
    assert list(paths.signed_lifts()) == [group.MIX]
    for i, a in enumerate(group.MIX):
        for j, b in enumerate(group.MIX):
            assert group.inner(a, b) == int(i == j)
            if i != j:
                assert sum(x*x*y*y > 0 for x, y in zip(a, b, strict=True)) == 2
    for f in (0, 3):
        for t, turn in enumerate(relation.FRAMES[f]):
            for k, shift in enumerate(relation.FRAMES[0]):
                assert tuple(turn[i] for i in shift) == relation.FRAMES[f][t ^ k]


def test_escape_price():
    s = (3+ROOT)/8
    for r in network.frames.turns:
        escape = sum(relation_trial.relative(r, 0)[2:])
        target = relation_trial.relative(r, 3)[0]
        if target > s:
            assert r == relation.FRAMES[3][0]
            assert escape == Q(1)/4
        assert target <= s+4*(1-s)*escape
    assert Q(1)/2 < s < Q(3)/4


def test_coarse_operators():
    # On a two-dimensional selected plane, a full trip there and back.
    x = (1, 0)
    rows = group.MIX
    s = (3+ROOT)/8
    a = ((s, Q(1)/4), (Q(1)/4, 1-s))
    d = (3+ROOT)/32
    for i, j in product(range(2), repeat=2):
        for tag in (0, 1):
            t = sum(rows[k][x[i]]*rows[k][x[j]] for k in range(4) if (k % 2 == 0) == tag)
            assert t == (a[i][j] if tag else int(i == j)-a[i][j])
        assert a[i][j]-group.inner(a[i], a[j]) == d*int(i == j)
    assert 0 < d < Q(1)/4
    assert paths.rates(False) == (3*s/4, 1, Q(3)/4, d*d, 0)
    assert paths.rates(True) == (3*s/4, 1, Q(7)/12, (11+3*ROOT)/512, 2*d*d)


@pytest.mark.parametrize("hidden", (False, True))
def test_every_public_path(hidden):
    # Propagate the actual branch probabilities, including private alternatives.
    def walk(history, states, shift, requests):
        request, *rest = requests
        frame, flag = request
        for outcome in range(4 if flag == 1 else 2):
            following = []
            for state, p in states:
                choices = group.alternatives(state, request, shift, hidden)
                assert sum(w for w, _ in choices) == 1
                for j, (w, v) in enumerate(choices):
                    if flag == 1:
                        tag = j ^ shift
                    elif hidden:
                        tag = int((j ^ shift) in ((0, 1) if frame == 0 else (0, 2)))
                        v = group.unit(j)
                    else:
                        tag = j
                    if tag == outcome and w > 0:
                        following.append(((frame, v), p*w))
            after = history+((frame, trial.choices(frame, flag == 1)[outcome]),)
            assert sum(p for _, p in following) == paths.weight(after, hidden)
            if rest and following:
                walk(after, following, shift, rest)

    for i in range(4):
        for suffix in (((0, 1),), ((3, 1),), ((3, -1), (0, -1), (0, 1))):
            walk(paths.OPEN, [((0, group.unit(i)), Q(1))], i ^ 1, [(3, -1), (0, -1), *suffix])


@pytest.mark.parametrize("i", range(4))
def test_complete_spheres(i):
    data = json.loads(Path(__file__).with_name("group.json").read_text(encoding="utf-8"))
    row = trial.collect(i//2, bool(i % 2))
    assert len(data) == 4 and row == data[i]
    c = row["counts"]
    pairs = (("selected", "launch"), ("inside", "repeat"), ("target", "across"),
             ("return", "long"), ("wrong", "long"))
    for (num, den), (a, b, d) in zip(pairs, row["rates"], strict=True):
        assert abs(c[num]/c[den]-(a+b*sqrt(5))/d) <= sqrt(log(800)/(2*c[den]))
        if a == b == 0:
            assert c[num] == 0
    assert c["inside"] == c["repeat"]
    alpha = 0.05/8
    lower = beta.ppf(alpha, c["target"], c["across"]-c["target"]+1)
    escape = 1-alpha**(1/c["repeat"])
    s = (3+sqrt(5))/8
    assert bool(lower > s+4*(1-s)*escape) == (i == 2)

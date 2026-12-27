"""Prove the worst-case sign count by a second, event-based bound."""

from collections import Counter
from itertools import product
from random import Random

import pytest

from ..janus import law, network
from . import sign_channel as channel, steering_prediction as solve
from .exact import Q, ROOT


def test_native_product_bias():
    positive = Q()
    for pole in network.ports:
        x, y = law.reports(0, 1, pole)
        if x == y:
            a, b = law.weight(1, pole)
            positive += Q(a, b)/40
    assert positive == (1+solve.G)/2


def test_all_replies():
    histogram = Counter()
    for a, b, j in product(solve.PORTS, solve.PORTS, (-1, 1)):
        target = (1+solve.conditional(a, b, j))/2
        rule = channel.compile_reply(target)
        n = len(rule)-1
        histogram[n] += 1
        assert min(rule) >= 0 and max(rule) <= 1
        assert sum(t*w for t, w in zip(rule, channel.counts(n), strict=True)) == target
        if n:
            with pytest.raises(ValueError, match="budget"):
                channel.compile_reply(target, n-1)
        assert channel.reply(a, b, j, Random(100*a+3*b+j)) in (-1, 1)
    assert histogram == {0: 8, 1: 45, 2: 8, 3: 1, 4: 1, 5: 2, 6: 2, 7: 2, 9: 1, 13: 2}


def test_twelve_fail():
    # Total variation between the two conjugate experiments bounds the
    # difference of the two acceptance probabilities for any rational rule.
    g = ROOT/5
    assert solve.conditional(1, 11, -1) == 2*g
    assert solve.conditional(7, 10, 1) == -2*g
    p, q = (1+g)/2, (1-g)/2
    for n in (12, 13):
        # Direct word recursion. Sum the positive difference on full strings.
        law_pair = {0: (Q(1), Q(1))}
        for _ in range(n):
            law_pair = {k: (law_pair.get(k, (0, 0))[0]*q+law_pair.get(k-1, (0, 0))[0]*p,
                            law_pair.get(k, (0, 0))[1]*p+law_pair.get(k-1, (0, 0))[1]*q)
                        for k in range(len(law_pair)+1)}
        tv = sum(max(Q(), x-y) for x, y in law_pair.values())
        assert (tv < 2*g) if n == 12 else (tv > 2*g)

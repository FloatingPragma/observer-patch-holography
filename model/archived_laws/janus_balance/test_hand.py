"""Independently certify the calibration cut, then compare the direct peer readings."""

from fractions import Fraction
import json
from math import log, sqrt
from pathlib import Path

import pytest

from . import hand, menu, rate, six
from .exact import Q
from .test_rate import S, cosine_bound, exp_bound


def test_cut():
    # Tight rational brackets verified by Taylor remainders. There is no
    # dependence on the precision of the local floating point library.
    z = 10**24
    a = Fraction(2214297435588181006034130, z)
    b = Fraction(2162493988169967650734851, z)
    gap = Fraction(2517005512327929625570386, z)
    unit = Fraction(1, z)
    for w, x in (((0, 1), a), (hand.WORD, b)):
        assert cosine_bound(x, 20)[0] > rate.geometry(w)[0] > cosine_bound(x+unit, 20)[1]

    def bias2(q):
        return ((q-1)/(q+1))**2

    assert bias2(exp_bound(gap, 42)[1]) < S < bias2(exp_bound(gap+unit, 42)[0])
    low = exp_bound(b*gap/(a+unit), 42)[0]
    high = exp_bound((b+unit)*(gap+unit)/a, 42)[1]
    radius2 = rate.limit(hand.WORD)[1]
    keep = 1-Fraction(hand.CUT, 2**64)
    assert (keep-Fraction(1, 2**64))**2*radius2 < bias2(low) < bias2(high) < keep**2*radius2


def test_stationary():
    for other in (False, True):
        for d in (-1, 1):
            chance = sum((1+d*six.contrast(menu.network.pole(k, d), v, ())) / 2
                         for k in (4, 5) for v in (4, 5) if not other or k != v)/(2 if other else 4)
            assert chance == (S if other else (1+S)/2)
        for j in menu.network.ports:
            measured = []
            for word in ((), hand.WORD):
                measured.append(chance*six.contrast(1, j, word)+(1-chance)*six.contrast(7, j, word))
            if other:
                assert measured[0] == measured[1] == rate.limit(hand.WORD)[4][j]
            elif j == 7:
                assert measured[0] != measured[1]


@pytest.mark.parametrize("arm", [False, True])
@pytest.mark.parametrize("other", [False, True])
def test_direct(arm, other):
    name = "hand.json" if other else "hand_original.json"
    data = json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))
    row = hand.collect(arm, other=other)
    assert len(data) == 2 and row == data[int(arm)]
    c, _, _, _, means = rate.limit(hand.WORD)
    _, axis = rate.geometry(hand.WORD)
    p = Q(hand.CUT)/2**64 if arm else Q()
    chance = S if other else (1+S)/2
    predictions = [(1-p)*(chance*menu.dot(j, 1)+(1-chance)*menu.dot(j, 7))
                   for j in hand.QUESTIONS]
    predictions.extend(c+(1-c)*axis[j][j] for j in hand.QUESTIONS)
    for (negative, positive), target in zip(row["signs"][:6], predictions, strict=True):
        n = positive+negative
        assert abs((positive-negative)/n-rate.number(target)) <= sqrt(2*log(1120)/n)
    neg, pos = row["signs"][-1]
    assert abs(neg/(neg+pos)-rate.number(p)/2) <= sqrt(log(1120)/(2*(neg+pos)))
    assert (neg > 0) == arm
    # The first experiment rejected the proposed stationary mean at 7.
    neg, pos = row["signs"][1]
    target = rate.number((1-p)*means[7])
    assert (abs((pos-neg)/(pos+neg)-target) <= sqrt(2*log(560)/(neg+pos))) == other

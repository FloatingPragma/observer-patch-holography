"""What joint information can hide from the two separate forward calibrations?"""

from itertools import product
import json
from pathlib import Path

from ..exact import Q, ROOT
from . import fork, law, return_choice as rc


def test_releases():
    data = json.loads(Path(__file__).with_name("return_choice.json").read_text(encoding="utf-8"))
    assert rc.results() == data
    assert data["arms"][1]["inverse"] > 0
    scores = list(rc.scores(data))
    assert len(scores) == 5
    assert all(abs(a-b) < radius for a, b, radius in scores)
    assert scores[1][0] > scores[1][2]


def test_setting_after_the_report():
    h, k = 0, 0
    for level in (0, 1):
        a = fork.settle(level, 138, reverse=True)
        j = rc.audit.shells(level)[0][h][k]
        b = fork.settle(level, 138, order=2, reverse=True, flip_reverse=(h, j))
        assert all(x[:4] == y[:4] for x, y in zip(a, b, strict=True))
        assert a[h][4].received == b[h][4].received
        assert {a[h][4].reply[k].q, b[h][4].reply[k].q} == {0, 1}


def test_every_sign_and_rotation():
    u = law.direction(4)
    for left, right in ((Q(1), Q()), (Q(), Q(1)), (fork.WEAK, fork.CLOCK)):
        for s, c, y, r in product((-1, 1), repeat=4):
            a, b = left*s, right*c
            v = fork.continuation(4, a, b)
            bias, mean = rc.forecast(a, b, y, r)
            assert bias == fork.WEAK*law.inner(law.M, v)-y*fork.CLOCK*fork.BIAS
            end = fork.update(v, r*fork.WEAK, -y*r*fork.CLOCK, False)
            assert mean == law.inner(end, u)
            if a == -r*fork.WEAK and b == -y*r*fork.CLOCK:
                assert end == u


def joint_limits(weight, first, second):
    return abs(first+second)-weight, weight-abs(first-second)


def parity_interval(y, mismatch, strength):
    # Return the possible product masses of two labels on this terminal class.
    # Within each (r, z) the two separate sign means have been fixed.
    low = high = Q()
    for r in (-1, 1):
        marginals = []
        for i in range(2):
            outcomes = []
            for sign in (-1, 1):
                a, b = (Q(sign), Q()) if i == 0 else (Q(), Q(sign))
                bias, mean = rc.forecast(a, b, y, r)
                z = -1 if mismatch else 1
                outcomes.append((1+a*rc.M+b*rc.B)*(1+r*bias)*(1+z*mean)/8)
            marginals.append((sum(outcomes), strength*(outcomes[1]-outcomes[0])))
        (w, m), (other, n) = marginals
        assert w == other
        l, h = joint_limits(w, m, n)
        assert l <= h
        low, high = low+l, high+h
    return low, high


def test_an_exact_rival_with_parity_dependent_returns():
    strength = Q(2)/(1+13*ROOT/25)
    prior = strength*(ROOT/5+rc.B)-1
    leak = rc.P*(7*strength/5-1)
    assert leak > 0
    # The same joint prior admits every native single-port continuation.
    for q in range(12):
        _, _, m, n = rc.first.moments(4, q)
        assert abs(strength*(m+n))-1 <= prior <= 1-abs(strength*(m-n))
    assert abs(strength*(rc.M+rc.B))-1 <= prior <= 1-abs(strength*(rc.M-rc.B))
    for y in (-1, 1):
        lo, hi = parity_interval(y, True, strength)
        assert lo <= y*leak <= hi
        assert (lo if y > 0 else -hi) == leak
        lo, hi = parity_interval(y, False, strength)
        assert lo <= prior-y*leak <= hi
        # At equal strength 5/7, zero parity in each class works for both choices.
        for mismatch in (False, True):
            lo, hi = parity_interval(y, mismatch, Q(5)/7)
            assert lo <= 0 <= hi

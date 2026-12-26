"""Sharp radial bounds and a certificate for the shortest second hand."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import log, sqrt
from pathlib import Path

import pytest

from ..janus import network
from . import clock, menu, rate
from .exact import Q, ROOT

A, B = clock.WORDS
C, D = (0, 1, 4), (0, 1, 8)
S = (1+ROOT/5)/2


@pytest.mark.parametrize("word", (A, B, C, D))
def test_axis_and_extreme_face(word):
    c, r2, face, weights, target = rate.limit(word)
    assert len(rate.FACES) == 20
    # Compare with direct composition, independently of the service tickets.
    for j in network.ports:
        v = tuple(menu.dot(i, j) for i in network.ports)
        for k in word:
            v = tuple(2*menu.dot(i, k)*v[k]-x for i, x in enumerate(v))
        assert v == tuple(rate.six.contrast(i, j, word) for i in network.ports)
    _, axis = rate.geometry(word)
    assert 0 < r2 < 1 and -1 < c < 1
    assert min(weights) >= 0 and sum(weights) == 1
    for i, j in product(network.ports, repeat=2):
        assert target[i]*target[j] == r2*axis[i][j]
    for i in network.ports:
        assert sum(menu.dot(i, j) for j in face) <= 1+2*rate.G
        assert target[i] == sum(w*menu.dot(i, v) for v, w in zip(face, weights, strict=True))
    assert sum(target[i] for i in face) == 1+2*rate.G


def test_exclude_original_pair():
    assert rate.limit(A)[:2] == (-Q(3)/5, S)
    assert rate.limit(B)[:2] == (-Q(23)/25, (15+6*ROOT)/40)
    assert rate.limit(B)[1] < S
    data = json.loads(Path(__file__).with_name("reference_signs.json").read_text(encoding="utf-8"))
    for row in data:
        n, p = row["signs"][2]
        low = (p-n)/(n+p)-sqrt(2*log(640)/(n+p))
        c, r2, *_ = rate.limit(B)
        assert 0.5 < low < rate.number(S)
        assert rate.required(c, low) > sqrt(rate.number(r2))


def test_shorter_words():
    assert rate.representatives(1) == [(0,)]
    assert rate.representatives(2) == [A]
    assert rate.representatives(3) == [(0, 1, 0), C, D]
    for word in ((0,), (0, 1, 0)):
        assert rate.geometry(word)[0] == -1
    for w, sign in ((C, 1), (D, -1)):
        c = rate.geometry(w)[0]
        assert c == (-5+4*sign*ROOT)/25
        x = 1-c*c
        assert x.a*x.a-5*x.b*x.b == Fraction(16**2*41, 125**2)


def test_steps_and_gaps():
    # These are different questions. One ratio concerns log eigenvalue gaps,
    # the other test measures the worst alias of an integer count from the words.
    r2 = rate.limit(D)[1]

    def norm(x):
        return x.a*x.a-5*x.b*x.b

    assert norm(S) == Fraction(1, 5)
    assert norm(r2) == Fraction(41, 125)
    assert norm(S/r2) == Fraction(25, 41)

    def cosine(word):
        x = rate.geometry(word)[0]
        a, b = Q(1), x
        for _ in range(11):
            yield b
            a, b = b, 2*x*b-a

    for word, lag, floor in ((C, 9, 53837), (D, 3, 8479)):
        losses = [2-x-y for x, y in zip(cosine(A), cosine(word), strict=True)]
        assert losses.index(min(losses))+1 == lag
        assert floor < 100000*min(losses) < floor+1


def cosine_bound(q, terms=9):
    # A Taylor remainder bounded by the next degree, including the zero term.
    term = total = Fraction(1)
    for k in range(1, terms+1):
        term *= -q*q/((2*k-1)*2*k)
        total += term
    error = abs(term)*q/(2*terms+1)
    return total-error, total+error


def exp_bound(q, terms=20):
    term = total = Fraction(1)
    for k in range(1, terms+1):
        term *= q/k
        total += term
    assert 0 < q < terms+1
    return total, total+term*q/(terms+1-q)


def angle(word, lower):
    lo, hi = Fraction(lower, 10000), Fraction(lower+1, 10000)
    assert 0 < lo < hi < 3
    assert cosine_bound(hi)[1] < rate.geometry(word)[0] < cosine_bound(lo)[0]
    return lo, hi


def test_short_clock_bounds():
    # Bound the target radius by rational operations alone.
    a, b = angle(A, 22142)
    x, y = Fraction(25170, 10000), Fraction(25171, 10000)
    assert ((exp_bound(x)[1]-1)/(exp_bound(x)[1]+1))**2 < S
    assert ((exp_bound(y)[0]-1)/(exp_bound(y)[0]+1))**2 > S
    for w, raw, bottom in ((C, 14123, 665), (D, 21624, 842)):
        g, h = angle(w, raw)
        low = exp_bound(g*x/b)[0]
        high = exp_bound(h*y/a)[1]
        assert Fraction(bottom, 1000) < (low-1)/(low+1)
        assert (high-1)/(high+1) < Fraction(bottom+1, 1000)
        assert Q(bottom+1)*Q(bottom+1)/1000000 < rate.limit(w)[1]


def pair_radii(word):
    _, r2, _, _, z = rate.limit(word)
    pairs = {}
    for i, j in combinations(network.ports, 2):
        if j == network.opp[i]:
            continue
        t = menu.dot(i, j)
        a, b = (z[i]-t*z[j])/(1-t*t), (z[j]-t*z[i])/(1-t*t)
        if min(a, b) >= 0 and a*z[i]+b*z[j] == r2:
            pairs[i, j] = r2/((a+b)*(a+b))
    return pairs


def test_fewest_inputs():
    assert pair_radii(C) == {(1, 10): (15-2*ROOT)/25}
    assert pair_radii(D) == {(1, 7): (15+2*ROOT)/25}
    assert rate.limit(D)[2:4] == ((0, 1, 7), (0, S, 1-S))
    # Three nonopposite ports give one intersection, unless their plane
    # contains the origin. Enumerate the intersection radii without a tolerance.
    _, r2, _, _, z = rate.limit(C)
    radii = set()
    for ids in combinations(network.ports, 3):
        a, b, d = (menu.dot(i, j) for i, j in combinations(ids, 2))
        det = 1+2*a*b*d-a*a-b*b-d*d
        if det == 0:
            assert any(network.opp[k] in ids for k in ids)
            continue
        adj = ((1-d*d, b*d-a, a*d-b), (b*d-a, 1-b*b, a*b-d), (a*d-b, a*b-d, 1-a*a))
        weights = [sum(x*z[i] for i, x in zip(ids, row, strict=True))/det for row in adj]
        if min(weights) >= 0:
            radii.add(r2/(sum(weights)*sum(weights)))
    assert len(radii) == 6 and max(radii) == r2
    assert max(radii-{r2}) == (15-2*ROOT)/25 < Q(65)*65/10000

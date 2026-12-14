"""Exact matching, sign and signed-return checks on the supplied integer witness."""

from fractions import Fraction
from itertools import permutations, product
import json

import numpy as np

from . import contact_clock as c


WORDS = np.array(list(product(range(3), repeat=5)))
WEIGHTS = 3 ** np.arange(4, -1, -1)
REV = WORDS[:, ::-1] @ WEIGHTS
SWAP = []
for j in range(4):
    order = np.arange(5)
    order[j : j + 2] = [j + 1, j]
    SWAP.append(WORDS[:, order] @ WEIGHTS)


def witness():
    """Assemble the two planes directly from the action on five letters."""
    raw = json.loads(c.WITNESS.read_bytes())
    d = np.zeros((2, 243, 243), dtype=np.int64)
    for p, a, b in zip(permutations(range(5)), raw["real"], raw["imag"], strict=True):
        assert type(a) is type(b) is int and max(abs(a), abs(b)) <= 100
        d[:, np.arange(243), WORDS[:, p] @ WEIGHTS] += np.array([a, b])[:, None]
    assert np.array_equal(d[0] + 1j * d[1], c.kernel())
    assert np.array_equal(d[0], d[0].T) and np.array_equal(d[1], -d[1].T)
    assert not d.trace(axis1=1, axis2=2).any()
    return d


def multiply_i(d):
    return np.stack((-d[1], d[0]))


def turn(d, *links):
    # Unnormalised (I+iS)D(I−iS). Divide by two for each contact.
    for i in links:
        s = SWAP[i]
        d = d + d[:, s][:, :, s] + multiply_i(d[:, s] - d[:, :, s])
    return d


def test_faithful_and_stationary():
    d = witness()
    # Block calculation with arbitrary-precision Python integers. Each block
    # keeps one multiset of the five colours. No off-block entries are dropped.
    labels = np.sort(WORDS, axis=1) @ WEIGHTS
    assert not d[:, labels[:, None] != labels].any()
    bound = 0
    for label in np.unique(labels):
        idx = np.flatnonzero(labels == label)
        a, b = d[:, idx][:, :, idx].astype(object)
        x, y = a, b
        for _ in range(4):
            x, y = a @ x - b @ y, b @ x + a @ y
        bound = max(bound, max((abs(x) + abs(y)).sum(axis=1)))
    receipt = json.loads(c.OUT.read_bytes())
    assert bound == receipt["fifth_power_bound"] == 101294348543136
    assert receipt["denominator"] == c.DEN == 640 and bound < c.DEN**5

    # Outside the power check the largest expansion uses at most six
    # contacts, then a sum of at most 243 terms, well within int64.
    assert 120 * 100 * 4**6 * 243 < 2**63
    after_a = turn(d, 0, 2)
    assert np.array_equal(after_a, 4 * d[:, REV][:, :, REV])
    assert np.array_equal(turn(after_a, 1, 3), 16 * d)


def test_grouped_words_and_eight_signs():
    d = witness()

    def grouped(i, j):
        # Before subdividing each unlike pair fairly into its two final bins.
        u, v = WORDS[:, i], WORDS[:, j]
        out = np.zeros((3, 2, 3, 2, 3), dtype=np.int64)
        key = (
            u,
            (u != WORDS[:, i ^ 1]).astype(int),
            v,
            (v != WORDS[:, j ^ 1]).astype(int),
            WORDS[:, 4],
        )
        np.add.at(out, key, d[0].diagonal())
        return out

    assert not grouped(1, 3).any()
    assert grouped(0, 2).any()
    # The maximally mixed part has odd rate 3/9. The correction to each
    # sign is zero since the trace against its exchange vanishes.
    for i, prefix in [
        (0, ()),
        (0, ()),
        (1, (0,)),
        (2, ()),
        (1, (2,)),
        (2, ()),
        (3, (2,)),
        (3, ()),
    ]:
        assert not turn(d, *prefix)[:, SWAP[i]].trace(axis1=1, axis2=2).any()


def test_signed_gain_from_both_instruments():
    d = witness()
    norm = 243 * c.DEN
    # Repeat = (5 + <S>)/8. I/243 contributes 2/3 to each.
    a = turn(d, 0, 2)
    marked = a + a[:, SWAP[0]][:, :, SWAP[0]]
    booked = turn(a, 0)
    changes = [
        Fraction(int(r[0, SWAP[i]].trace()), 8 * denom * norm)
        for i, r, denom in [(0, d, 1), (1, a, 4), (1, marked, 8), (1, booked, 8)]
    ]
    assert changes == [0, 0, Fraction(-1, 360), Fraction(-1, 180)]
    gain = changes[1] + changes[2] - changes[3]
    assert gain == Fraction(1, 360)

    # Negative minus positive launch at 290 equals −i[Y,D] since
    # 2 sin(π/6)=1. The maximally mixed contribution is zero throughout.
    x, y = (WORDS[:, :2] == 0).astype(np.int64).T
    signed = multiply_i(d) * (y[None, :] - y[:, None])
    first = turn(signed, 0, 2)
    assert not (first.diagonal(axis1=1, axis2=2) @ x).any()
    before_scan = turn(first, 1, 3)

    def echo(mask):
        final = turn(before_scan * mask, 0, 2)
        re, im = final.diagonal(axis1=1, axis2=2) @ y
        assert im == 0
        return Fraction(int(re), 64 * norm)

    # Coefficients of 1, exp(i scan), exp(−i scan) at the final 290 hit.
    assert echo(x[:, None] == x[None, :]) == -gain / 2
    assert echo(x[:, None] > x[None, :]) == gain / 2
    assert echo(x[:, None] < x[None, :]) == gain / 2

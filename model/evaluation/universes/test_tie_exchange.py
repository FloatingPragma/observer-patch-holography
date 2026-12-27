"""An independent check of tie costs, loss of a returned sign and reversibility."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import pytest

from . import nine_doors as lab
from .tie_exchange import exchange, return_histogram, send


def test_each_residue():
    for k in range(-9, 10):
        row = (k, 2, -3, 5, 1, -3, 0, 0, -2)
        exact = lab.balance(row)
        draws = [send(row, t) for t in range(9)]
        for t, out in enumerate(draws):
            assert out == send(row, t, reverse=True)
            assert sum(out) == sum(row)
            assert send(out, t) == row
            combined = [a+b for a, b in zip(row, out, strict=True)]
            assert max(combined)-min(combined) <= 1
        assert tuple(F(sum(d), 9) for d in zip(*draws)) == exact
        for width in (1, 3):
            n = 9//width
            r = 2*sum(row) % n

            def squares(xs):
                return sum(sum(xs[i:i+width])**2 for i in range(0, 9, width))

            assert F(sum(map(squares, draws)), 9) == squares(row)+F(r*(n-r), n)
        for t in range(3):
            # One trit determines all three side sums.
            sides = {tuple(sum(d[i:i+3]) for i in range(0, 9, 3)) for d in draws[t::3]}
            assert len(sides) == 1
    with pytest.raises(ValueError):
        send((0,)*9, 9)


def test_return_law():
    # Independent three-side calculation. The missed side is uniform on the
    # first exchange. A signed unit returns with reversed sign in one case
    # out of three. Zero input cannot contribute.
    hits = Counter()
    for missed, *choices in product(range(3), repeat=4):
        sides = [int(i != missed)-int(i == 0) for i in range(3)]
        hits[-sum(x for x, c in zip(sides, choices, strict=True) if c == 0)] += 1
    assert hits == {-2: 2, -1: 27, 0: 48, 1: 4}
    forecast = {k: F(v, 81) for k, v in hits.items()}
    for level in (0, 1):
        chart = lab.contacts(level)
        assert return_histogram(chart, 0) == forecast
        assert return_histogram(chart, 0, 9) == {-3: 1}
        assert return_histogram(chart, 0, 27) == {-9: 1}


def test_noise_bound_for_any_tickets():
    for level in (0, 1):
        near = lab.contacts(level)
        n = len(near)
        rows = [(0,)*9 for _ in near]
        rows[0] = (1,)+(0,)*8
        target = [(0, 0, 0) for _ in near]
        target[0] = (1, 0, 0)
        for t in range(1, 17):
            rows = exchange(near, rows, [(t*i+2*t+i) % 9 for i in range(n)])
            target = [tuple(F(2, 3)*sum(target[j])-target[j][near[j].index(i)]
                            for j in contacts) for i, contacts in enumerate(near)]
            err = sum((sum(r[3*j:3*j+3])-a)**2
                      for r, s in zip(rows, target, strict=True) for j, a in enumerate(s))
            assert err <= F(2*n*t*t, 3)
            assert sum(map(sum, rows)) == 1

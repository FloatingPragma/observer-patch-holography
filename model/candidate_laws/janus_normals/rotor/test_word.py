from itertools import product
from random import Random

import numpy as np
import pytest

from . import extension, order, search, word
from .. import law


def test_unrestricted_census():
    assert search.census() == (456, 192)


def test_all_support_bounds_and_round_trip():
    assert word.support() == (105, 60)
    for v in (0, 9):
        for axes in [(0,), (0, 1), (0, 2), (0, 1)*10, (0, 1)*50]:
            target = word.history(v, axes)
            signs = word.decompose(target)
            for q in law.PORTS:
                x, y, w = word.compare(signs, q, Random(q))
                assert x*y == w and abs(w) == 1
            reverse = tuple(law.network.opp[p] for p in axes[::-1])
            assert word.history(v, axes+reverse) == word.history(v, ())
    invalid = list(word.history(1, ()))
    invalid[1] = invalid[1]+word.ONE
    with pytest.raises(ValueError):
        word.decompose(invalid)


def test_real_rotation_and_integer_certificate():
    for v, p, b in product((1, 5, 9), (0, 4), law.PORTS):
        target = word.history(v, (p, b))
        a, c = extension.target(p, b, v)
        assert all(word.Number(5)*x == word.Number(int(y), int(z))
                   for x, y, z in zip(target, a, c, strict=True))
        direct = order.turn(law.V[b], order.turn(law.V[p], law.V[v]))
        assert np.isclose(direct@direct, 1., atol=1e-14)
    # Acute and obtuse composite traces have noninteger norms.
    for b, (m, n) in ((1, (7, 1)), (2, (3, 4))):
        x = order.turn
        composite = np.array([x(law.V[b], x(law.V[0], axis)) for axis in np.eye(3)])
        assert abs(np.trace(composite)+1-((m+n*(1+5**.5)/2)/5)**2) < 1e-13
        assert (m*m+m*n-n*n) % 25 != 0


def test_arrival_race_changes_a_public_answer():
    xy = word.history(9, (0, 1))
    yx = word.history(9, (1, 0))
    assert word.Number(25)*(xy[0]-yx[0]) == word.Z*word.Number(4, 2)
    assert (xy[0]-yx[0])/(word.TWO*word.Z) > word.Number(14)/word.Number(100)


def test_inverse_replies_and_length():
    base = word.history(9, ())
    assert word.history(9, (0,)*10) == base
    assert word.history(9, (0, 1)*5)[9] != base[9]
    assert len({word.history(9, (0, 1)*n) for n in range(16)}) == 16
    for m in range(4):
        for n in range(4):
            answer = word.history(9, (0, 1)*m + (2, 3)*n)
            assert (answer[9] == word.Z) == (m == n)


def test_exact_sampler_prefixes():
    class Fixed:
        def __init__(self, bits):
            self.bits = iter(bits)

        def getrandbits(self, n):
            assert n == 1
            return next(self.bits)

    assert word.sample(word.ONE, Fixed([])) == 1
    assert word.sample(-word.ONE, Fixed([])) == -1
    assert word.sample(word.ZERO, Fixed([0])) == 1
    assert word.sample(word.ZERO, Fixed([1])) == -1
    mean = word.Number(-3, 2)
    assert word.sample(mean, Fixed([1, 0, 0, 0])) == 1
    assert word.sample(mean, Fixed([1, 1])) == -1
    with pytest.raises(ValueError):
        word.sample(word.TWO, Fixed([]))

"""Check the direct formula independently of the scheduler."""

import pytest

from . import direct, network
from .law import Page


@pytest.mark.parametrize(
    "level,seed,count",
    [(0, 321, 27), (0, 881, 26), (1, 321, 110), (1, 881, 114), (1, 20261224, 120)],
)
def test_all_books(level, seed, count):
    assert direct.audit(level, seed) == (20 * 4**level, count)


def test_factorization_and_controls():
    for p in network.ports:
        for u in network.ports:
            assert network.side(network.opp[p], u) == -network.side(p, u)
    a, b, flipped = direct.controls()
    assert direct.recover(a) != direct.recover(b)
    assert direct.recover(a) != direct.recover(flipped)
    with pytest.raises(ValueError):
        direct.recover([Page(1, 0, -1, 1)])


def test_worst_case_public_information():
    from itertools import product

    questions = (1, 0, 1)
    journals = set()
    for poles in product(network.ports, repeat=3):
        entry = (0, tuple(zip(questions, poles, strict=True)))
        data = direct.factors(entry)
        pages = direct.solve(data)
        assert direct.recover(pages) == data
        journals.add(pages)
    assert len(journals) == 64
    assert len({tuple(p.w for p in row) for row in journals}) == 8

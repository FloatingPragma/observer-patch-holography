"""Necessary comparisons for an added source response. No new law is run here."""

from itertools import combinations
from ..janus_carry.reader import reduce_row
from .trial import neighbours


def constraints(n):
    """Unknown table bit for each input pattern and output home."""

    def bit(x, i):
        return 1 << (n * x + i)

    for x in range(1 << n):
        if x.bit_count() < 2:
            for i in range(n):
                yield bit(x, i)
        yield sum(bit(x, i) for i in range(n))
        for i, j in combinations(range(n), 2):
            yield bit(x, i) ^ bit(x ^ (1 << j), i) ^ bit(x, j) ^ bit(x ^ (1 << i), j)


def test_dimensions():
    for n in range(1, 5):
        basis = {}
        for equation in constraints(n):
            key, _ = reduce_row(basis, equation, 0)
            if key:
                basis[key.bit_length() - 1] = key, 0
        assert n * (1 << n) - len(basis) == int(n == 4)


def response(x):
    """Flip a slot when two or three of the other three launches are set."""
    return sum(1 << i for i in range(4) if (x & ~(1 << i)).bit_count() >= 2)


def test_table():
    table = sum(response(x) << (4 * x) for x in range(16))
    assert table != 0
    assert all((table & r).bit_count() % 2 == 0 for r in constraints(4))
    # The change of one probe on a different receiver equals the difference
    # of the other two background bits, for every input.
    for x in range(16):
        for i in range(4):
            delta = response(x) ^ response(x ^ (1 << i))
            assert ((delta >> i) & 1) == 0
            for j in range(4):
                if i != j:
                    others = x & ~((1 << i) | (1 << j))
                    assert (delta >> j) & 1 == others.bit_count() % 2


def test_screen_support():
    for level in (0, 1):
        near = neighbours(level)
        stars = [{h, *row} for h, row in enumerate(near)]
        for h, row in enumerate(near):
            # No triangle can support a nonlinear term in a single step.
            assert all(not set(near[j]).intersection(row) for j in row)
            assert len(stars[h]) == 4
            # Every pair of neighbours has a unique common neighbour.
            for i, j in combinations(row, 2):
                assert set(near[i]).intersection(near[j]) == {h}
                (k,) = set(row) - {i, j}
                # Adding the same term at every centre cannot cancel this pair.
                flips = set()
                for star in stars:
                    if {i, j} <= star:
                        flips ^= star - {i, j}
                assert flips == {h, k}

"""Response to one controlled visit on the two-record observer protocol."""

from functools import lru_cache
import numpy as np
import sympy as sp

from . import return_modes as r


@lru_cache(maxsize=None)
def controlled(turns, at=3):
    """B, A, B, A, B. Replace just 23 at 'at' by T^turns."""
    assert at in (1, 3, 5) and 0 <= turns <= 3
    U = np.eye(729, dtype=complex)
    n = 0
    for visit in range(1, 6):
        for edge in range((visit + 1) % 2, 5, 2):
            for _ in range(turns if (edge, visit) == (2, at) else 1):
                U = r.visits(U, edge)
                n += 1
    return r.coefficients(U, n, 2)


def response():
    hold, one, two, three = [controlled(k) for k in range(4)]
    assert one == r.readings()["B5"]
    assert two + hold == one + three
    return (hold + two) / 2, (hold - two) / 2, (one - three) / 2


def calendar():
    return r.matrix("one")[:6, :].col_join(controlled(0))


def derive():
    base, cosine, sine = response()
    at_half = -cosine
    assert base + sine == r.readings()["B5"]
    M = calendar()
    check = r.readings()["B6"].col_join(at_half)
    return M.col_join(check) * r.moments().inv(), check * M.inv()


def integers(matrix):
    for row in matrix.tolist():
        n = sp.ilcm(*[x.q for x in row])
        yield [int(n), *[int(x * n) for x in row]]


if __name__ == "__main__":
    for block in derive():
        for values in integers(block):
            print(*values)

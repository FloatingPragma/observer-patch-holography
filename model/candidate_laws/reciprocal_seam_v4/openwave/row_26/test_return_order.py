"""Exact calendar check by integer colour words and the ray moment, no fitted inputs."""

from functools import lru_cache
from math import factorial, prod

import numpy as np
import sympy as sp

PARTS = ((6, 0, 0), (5, 1, 0), (4, 2, 0), (4, 1, 1), (3, 3, 0), (3, 2, 1), (2, 2, 2))
NORM = tuple(factorial(6) // prod(map(factorial, p)) for p in PARTS)
WORD = np.arange(729).reshape((3,) * 6)
SWAP = [WORD.swapaxes(i, i + 1).ravel() for i in range(5)]
REST = np.indices((3,) * 5).reshape(5, -1)
REST_COUNTS = np.stack([(REST == c).sum(0) for c in range(3)])
# For initial measured colour h and five other input letters, pick one
# representative of each symmetric monomial. Never divide by orbit size.
SELECT = np.array(
    [
        [
            (
                REST_COUNTS + np.eye(3, dtype=int)[:, h, None] == np.array(p)[:, None]
            ).all(0)
            for h in range(3)
        ]
        for p in PARTS
    ],
    dtype=np.int64,
)


# Times 20, the scaled third moment 3 E[|v_h v_a v_b|²].
def weight(h, a, b):
    return prod(factorial((h, a, b).count(c)) for c in range(3))


MOMENT = np.array(
    [[[weight(h, a, b) for b in range(3)] for a in range(3)] for h in range(3)]
)


def row(re, im, i, j):
    """Return coefficient numerators. Divide by 20 times the squared turn norm."""

    def collect(u):
        # Output j, its other five, input i, its other five.
        return np.moveaxis(u.reshape((3,) * 12), (j, i + 6), (0, 6)).reshape(
            3, 243, 3, 243
        )

    a, b = collect(re), collect(im)
    square = (a * a + b * b).sum(axis=1)
    # Different launch colours can interfere only on equal input/output colours.
    r = np.einsum("azaq->azq", a)
    s = np.einsum("azaq->azq", b)
    cross = np.einsum("azq,bzq->abq", r, r) + np.einsum("azq,bzq->abq", s, s)
    cross[np.arange(3), np.arange(3)] = 0
    freq = np.einsum("hab,abq->hq", MOMENT, square + cross)
    return tuple(map(int, np.einsum("shq,hq->s", SELECT, freq)))


@lru_cache(maxsize=1)
def tables():
    readings = {}
    for first, origin in enumerate(("B", "A")):
        re = np.eye(729, dtype=np.int64)
        im = np.zeros_like(re)
        norm = 20
        for k in range(8 if origin == "A" else 7):
            if k:
                for edge in range((first + k - 1) % 2, 5, 2):
                    perm = SWAP[edge]
                    re, im = re - im[perm], im + re[perm]
                    norm *= 2
            for i in range(6):
                for j in range(6):
                    if k == 7 and (i, j) != (2, 2):
                        continue
                    raw = row(re, im, i, j)
                    assert all(
                        0 <= x <= 3 * norm * y for x, y in zip(raw, NORM, strict=True)
                    )
                    readings[origin, k, i, j] = (raw, norm)
    return readings


def exact(stops):
    out = [NORM]
    for key in stops:
        nums, den = tables()[key]
        out.append([sp.Rational(x, den) for x in nums])
    return sp.Matrix(out)


def test_independent_signal_and_calendars():
    x, y, z = sp.symbols("x y z")
    s = x + y + z
    expected = sp.Poly(
        (
            37 * s**6
            + 11 * s**4 * (x * x + y * y + z * z)
            - 6 * s**3 * (x**3 + y**3 + z**3)
        )
        / 80,
        x,
        y,
        z,
    )
    assert list(exact([("A", 2, 2, 2)]).row(1)) == [
        expected.coeff_monomial(p) for p in PARTS
    ]
    early = [("A", k, 2, 2) for k in range(1, 5)]
    mixed = early + [("A", 5, 2, 3), ("B", 5, 2, 2)]
    assert exact(mixed).det() == sp.Rational(859340097, 26843545600000)
    assert exact([("B", k, 2, 2) for k in range(1, 7)]).det() == -sp.Rational(
        4467824487, 429496729600000
    )
    assert exact(early + [("A", k, 2, 2) for k in (6, 7)]).det() != 0


def test_calendar_lower_bounds():
    def ranks(origins, same):
        # Rank ignores each individual denominator. Include k=0 between
        # distinct holders as a permitted question where applicable.
        out = []
        span = [NORM]
        for k in range(7):
            span.extend(
                raw
                for (cut, n, i, j), (raw, _) in tables().items()
                if n == k and cut in origins and (not same or i == j)
            )
            cols = sp.Matrix(span).T.columnspace()
            span = [list(v) for v in cols]
            out.append(len(cols))
        return out

    assert ranks("A", True) == [1, 2, 3, 4, 5, 5, 6]
    assert ranks("B", True) == ranks("AB", True) == [1, 2, 3, 4, 5, 6, 7]
    assert ranks("B", False) == ranks("A", False) == [2, 2, 3, 4, 5, 6, 7]
    assert ranks("AB", False) == [2, 2, 3, 4, 5, 7, 7]
    for cut in ("A", "B"):
        full = {
            (i, j)
            for i in range(6)
            for j in range(6)
            if sp.Matrix([NORM] + [tables()[cut, k, i, j][0] for k in range(7)]).rank()
            == 7
        }
        assert full == (set() if cut == "A" else {(2, 2), (2, 3), (3, 2), (3, 3)})

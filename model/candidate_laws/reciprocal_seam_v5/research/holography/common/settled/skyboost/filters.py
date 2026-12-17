"""Finite neutral exchange words for two tensor surveys at the six-home fork."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import groupby

import numpy as np

from ..sky import sky


def simplify(word):
    """Remove complete turns on one pair. Keep every helper question."""
    return "".join(
        symbol * (len(list(run)) % 4) if symbol.isdigit() else "".join(run)
        for symbol, run in groupby(word)
    )


def adjoint(word):
    """Adjoint between fresh two-rail boundaries, with empty helpers checked."""
    return simplify("".join(x * (3 if x.isdigit() else 1) for x in word[::-1]) + "hj")


def echo(pre):
    forward = pre.translate(str.maketrans("01", "12"))
    return simplify(forward + "11" + adjoint(forward))


def turn(word, rotation):
    if not rotation:
        return word
    return simplify(adjoint(rotation) + word + rotation)


HALF = "1h111h"
ROTATE_Z = "00100h111h"
# Attenuate the first rail by t twice and the second by its conjugate twice.
MINUS_Y_HALF = "001h100h111h111h00"


@dataclass(frozen=True)
class Filter:
    code: str
    a: int
    b: tuple
    denominator: int

    @property
    def target(self):
        return (
            self.a * sky.EYE + np.einsum("i,ijk->jk", self.b, sky.PAULI)
        ) / self.denominator

    @property
    def normal(self):
        n = sum(x * x for x in self.b)
        d = self.a**2 - n
        return tuple(
            F(z, d) for z in (self.a**2 + n, *(2 * self.a * x for x in self.b))
        )

    @property
    def gain(self):
        return F(self.a**2 - sum(x * x for x in self.b), self.denominator**2)

    @property
    def back(self):
        # Y K^t Y/4 is the two by two adjugate divided by four.
        return simplify(MINUS_Y_HALF + self.code[::-1] + "hj" + MINUS_Y_HALF)


def survey(gentle):
    yield Filter("", 1, (0, 0, 0), 1)
    axial = HALF if gentle else "00" + echo("01") + "00" + HALF * 2
    for i, rotation in enumerate(("0" + adjoint(ROTATE_Z), "0", "")):
        for sign in (1, -1):
            flip = "00" if sign < 0 else ""
            b = tuple(sign * int(j == i) for j in range(3))
            code = turn(simplify(flip + axial + flip), rotation)
            yield Filter(code, 3 if gentle else 2, b, 8 if i == 0 else 4)

    # Split C onto H. Attenuate H only in the slower survey. Mix A,H.
    split = "1" + ("2j222j" if gentle else "") + "0011100h"
    middle = echo("0001011") if gentle else HALF
    pair = split + middle + adjoint(split)
    for i, rotation in ((2, ""), (1, "000"), (0, "000" + ROTATE_Z)):
        b = tuple(int(j != i) for j in range(3))
        yield Filter(
            turn(pair, rotation),
            4 if gentle else 2,
            b,
            (8 if gentle else 4) * (2 if i == 0 else 1),
        )


def exact(code):
    """Gaussian integers over powers of two, one column for each entrance."""

    def column(initial):
        d = 1
        x = [(int(j == initial), 0) for j in range(4)]
        for op in code:
            if op in "hj":
                x[2 + int(op == "j")] = (0, 0)
                continue
            j = int(op)
            (a, b), (c, e) = x[j : j + 2]
            x = [(2 * m, 2 * n) for m, n in x]
            x[j : j + 2] = [
                (a + b + c - e, b - a + e + c),
                (a - b + c + e, b + a + e - c),
            ]
            d *= 2
        assert x[2:] == [(0, 0), (0, 0)]
        return [(F(m, d), F(n, d)) for m, n in x[:2]]

    cols = [column(i) for i in range(2)]
    return [[cols[i][j] for i in range(2)] for j in range(2)]


def certify(f):
    x, y, z = f.b
    for code, den, s in ((f.code, f.denominator, 1), (f.back, 4 * f.denominator, -1)):
        expected = [
            [(f.a + s * z, 0), (s * x, -s * y)],
            [(s * x, s * y), (f.a - s * z, 0)],
        ]
        actual = exact(code)
        assert [[(re * den, im * den) for re, im in row] for row in actual] == expected
    return True

"""Rational enclosures from counts. No chart, orbital amplitudes or labels."""

from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations
from math import ceil, floor, isqrt

TOL = F(1, 500)
SCALE = 10**12
REF = (2, 5, 6, 7)


@dataclass(frozen=True)
class Bounds:
    lo: F
    hi: F

    def __post_init__(self):
        assert self.lo <= self.hi

    def __add__(self, b):
        return Bounds(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b):
        return Bounds(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, b):
        v = [x * y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Bounds(min(v), max(v))

    def __truediv__(self, b):
        assert b.lo > 0
        return self * Bounds(1 / b.hi, 1 / b.lo)

    def square(self):
        p = self * self
        return Bounds(max(F(0), p.lo), p.hi)

    def root(self):
        assert self.hi >= 0

        def f(x):
            return isqrt(floor(max(F(0), x) * SCALE * SCALE))

        return Bounds(F(f(self.lo), SCALE), F(1 + f(self.hi), SCALE))

    def report(self):
        return [floor(self.lo * 10**7) / 10**7, ceil(self.hi * 10**7) / 10**7]


ZERO = Bounds(F(0), F(0))
ONE = Bounds(F(1), F(1))


def ball(a, tol=TOL):
    return Bounds(a - tol, a + tol)


def fractions(row, complement):
    assert len(row) == 3 and min(row) >= 0
    p, q = (F(x, sum(row)) for x in row[:2])
    return (F(1, 2) - p, F(1, 2) - q) if complement else (p, q)


def point(training, complement, tol=TOL):
    (a, b), (c, d), (e, f) = (fractions(row, complement) for row in training)
    a, b, r, s = (ball(x, tol) for x in (a, b, (c - d) / 2, (e - f) / 2))
    det = a * b - r.square() - s.square()
    assert b.lo > 0
    return (r / b, s / b, det.root() / b)


def det_box(points):
    delta = [[p - q for p, q in zip(row, points[0], strict=True)] for row in points[1:]]
    out = ZERO
    for ix in permutations(range(3)):
        term = delta[0][ix[0]] * delta[1][ix[1]] * delta[2][ix[2]]
        out = out + term if (ix[1] - ix[0]) % 3 == 1 else out - term
    return out


def distance(p, q):
    return sum(((x - y).square() for x, y in zip(p, q, strict=True)), ZERO)


def response(d):
    return ONE / (ONE + d)


def direct(rows, i, j, complement, tests, tol=TOL):
    # Unconditional chances, with a fresh pair of terminal counts.
    def two(row):
        return [ball(t, tol) for t in fractions(row, complement)]

    a, b = two(tests[0])
    c, d = two(tests[1])
    g, h = two(rows[i][0])[1], two(rows[j][0])[1]
    return ((a * d).root() - (b * c).root()).square() / (g * h)


def enclose(section, bank, mode):
    data = section["teams"][bank]
    rows = dict(zip(section["stops"], data["training"], strict=True))
    comp = bank == 1 and mode == "free"
    coords = {n: point(row, comp) for n, row in rows.items()}
    passes = 0
    selected = {}
    for i, j, x, y in data["pairs"]:
        observed = direct(rows, i, j, comp, (x, y))
        best = distance(coords[i], coords[j])
        assert observed.lo <= best.hi
        passes += 1
        if (i, j) == (4, 5):
            selected = {
                "response_at_fresh_filter": response(observed).report(),
                "response_at_optimum": response(best).report(),
                "squared_range_at_optimum": best.report(),
            }
    info = {"checks": passes, "four_five": selected}
    if mode == "free":
        det = det_box([coords[x] for x in REF])
        info["reference_determinant"] = det.report()
        info["drop_imaginary"] = det_box(
            [(coords[x][0], ZERO, coords[x][2]) for x in REF]
        ).report()
    return info

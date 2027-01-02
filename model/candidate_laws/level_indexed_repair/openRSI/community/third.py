"""Exact construction and controls for THIRD.md. Run python3 -IBS third.py."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from math import isqrt


BITS = (0, 1)
B, E0, E1, G = LISTS = ((1, 1), (1, 0), (0, 1), (0, 0))
PAIRS = tuple(product(LISTS, repeat=2))
THIRD = F(1, 3)


@dataclass(frozen=True)
class Number:
    """a + b sqrt(d), in one fixed rational or real quadratic field."""

    a: F
    b: F
    d: F

    def scalar(self, value):
        if isinstance(value, Number):
            assert self.d == value.d
            return value
        return Number(F(value), F(0), self.d)

    def __add__(self, value):
        v = self.scalar(value)
        return Number(self.a + v.a, self.b + v.b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return Number(-self.a, -self.b, self.d)

    def __sub__(self, value):
        return self + (-value)

    def __rsub__(self, value):
        return -self + value

    def __mul__(self, value):
        v = self.scalar(value)
        return Number(
            self.a * v.a + self.b * v.b * self.d, self.a * v.b + self.b * v.a, self.d
        )

    __rmul__ = __mul__

    def __rtruediv__(self, value):
        norm = self.a**2 - self.b**2 * self.d
        return Number(value * self.a / norm, -value * self.b / norm, self.d)

    def negative(self):
        if not self.a or not self.b or (self.a < 0) == (self.b < 0):
            return self.a < 0 or self.b < 0
        return (self.a < 0) == (self.a**2 > self.b**2 * self.d)

    def __lt__(self, value):
        return (self - value).negative()


def rational(x):
    return Number(F(x), F(0), F(0))


def roots(poly):
    """Real zeros, folding rational square roots before any field division."""
    a, b, c = poly
    if not a:
        if b:
            yield rational(-c / b)
        return
    d = b * b - 4 * a * c
    if d < 0:
        return
    root = F(isqrt(d.numerator), isqrt(d.denominator))
    for s in (-1, 1):
        if root**2 == d:
            yield rational((-b + s * root) / (2 * a))
        else:
            yield Number(-b / (2 * a), F(s) / (2 * a), d)


def marginals(mass):
    """Check visible independence on all four setting pairs."""
    assert min(mass.values()) >= 0 and sum(mass.values()) == 1
    left = [sum(v for (i, j), v in mass.items() if i[x]) for x in BITS]
    right = [sum(v for (i, j), v in mass.items() if j[z]) for z in BITS]
    for x, z in product(BITS, repeat=2):
        joint = sum(v for (i, j), v in mass.items() if i[x] and j[z])
        assert joint == left[x] * right[z]
    return left, right


def endpoints(marginal):
    """The two couplings of interest, at one third and two thirds of the interval."""
    a, b = marginal
    lo, hi = max(F(0), a + b - 1), min(a, b)
    out = []
    for t in (THIRD, 2 * THIRD):
        x = lo + t * (hi - lo)
        out.append(dict(zip(LISTS, (x, a - x, b - x, 1 - a - b + x), strict=True)))
    return out


def candidates(p, delta, q, end, target):
    """Eliminate Charlie's single variable. Try endpoints and tight lower/upper pairs."""
    yield rational(F(1, 2))
    yield rational(0)
    yield rational(1)
    if q == end:
        for (i, j), v in target.items():
            yield from roots((F(0), q[j] * delta[i], q[j] * p[i] - v))
        return
    # y runs over [0,h] in actual probability units. Add these constant
    # bounds as artificial lower and upper cells of numerator zero.
    h = end[B] - q[B]
    lower = {(F(0), F(1), F(0), F(0))}
    upper = {(F(0), F(1), F(0), h)}
    for (i, j), v in target.items():
        if v:
            side = lower if j in (B, G) else upper
            side.add((v, p[i], delta[i], q[j]))
    for (u, a, b, c), (v, d, e, f) in product(lower, upper):
        # u/(a+br) - c <= f - v/(d+er)
        yield from roots(
            (
                (c + f) * b * e,
                (c + f) * (a * e + b * d) - u * e - v * b,
                (c + f) * a * d - u * d - v * a,
            )
        )


def solve(mass, rate=THIRD):
    """For a rational shared list-pair law return exact priors in the middle thirds."""
    left, right = marginals(mass)
    p, last = endpoints(left)
    q, end = endpoints(right)
    delta = {i: last[i] - p[i] for i in LISTS}
    target = {key: rate * value for key, value in mass.items()}
    for r in candidates(p, delta, q, end, target):
        if r < 0 or -r < -1:
            continue
        alice = {i: p[i] + delta[i] * r for i in LISTS}
        y = r.scalar(0)
        for (i, j), value in target.items():
            if j in (B, G) and value:
                y = max(y, value / alice[i] - q[j])
        if -y < q[B] - end[B]:
            continue
        charlie = {j: q[j] + (y if j in (B, G) else -y) for j in LISTS}
        if all(not (alice[i] * charlie[j] < v) for (i, j), v in target.items()):
            return alice, charlie
    return None


def verify(mass):
    """Bob reveals each pair on success. Compare every entry including erasures."""
    left, right = marginals(mass)
    p, q = solve(mass)
    zero = p[B].scalar(0)
    failure = Counter()
    for i, j in PAIRS:
        prior = p[i] * q[j]
        selected = THIRD * mass.get((i, j), 0)
        assert not (prior < selected)
        prob = selected / prior if prior != zero else zero
        assert not (prob < 0 or -prob < -1)
        assert prior * prob == zero.scalar(selected)
        for x, z in product(BITS, repeat=2):
            failure[x, z, i[x], j[z]] += prior * (1 - prob)
    for x, z, a, c in product(BITS, repeat=4):
        u = left[x] if a else 1 - left[x]
        v = right[z] if c else 1 - right[z]
        assert failure[x, z, a, c] == zero.scalar((1 - THIRD) * u * v)
    return p, q


def check():
    sharp = {(B, B): F(1, 9)}
    for i in (E0, E1):
        sharp[i, G] = sharp[G, i] = F(2, 9)
    p, q = verify(sharp)
    assert p == q and p[B] * q[B] == p[B].scalar(F(1, 27))
    assert solve(sharp, THIRD + F(1, 10**12)) is None
    # Relabeling the four settings' outcomes can change the maximizing cells.
    for a, b, c, d in product(BITS, repeat=4):
        flipped = {
            ((i[0] ^ a, i[1] ^ b), (j[0] ^ c, j[1] ^ d)): w
            for (i, j), w in sharp.items()
        }
        verify(flipped)
    # Replace selected responses by fixed outputs, including deterministic limits.
    for mask in product(BITS, repeat=4):
        mixed = Counter()
        for (i, j), w in sharp.items():
            u, v, x, y = (bit * flag for bit, flag in zip(i + j, mask, strict=True))
            mixed[(u, v), (x, y)] += w
        verify(mixed)
    # A shared law that hides correlation in the lists while preserving all
    # four observed products, with unequal setting probabilities on both wings.
    for i, j in PAIRS:
        varied = Counter()
        for (u, v), mass in sharp.items():
            for x, y in product(BITS, repeat=2):
                varied[(u, i)[x], (v, j)[y]] += mass * (3 - 2 * x) * (2 - y) / 12
        verify(varied)
    print(
        "Sharp rate 1/3, 16 relabelings, 16 deterministic controls and 16 mixtures checked."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

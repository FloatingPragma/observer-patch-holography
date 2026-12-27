"""Exact continuation for a finite sequence of unread comparisons.

This is a construction on the interface. It does not insert extra events in a release.
"""

from dataclasses import dataclass
from fractions import Fraction
from functools import cache
from itertools import combinations

from . import extension, search, service
from .. import law


@dataclass(frozen=True)
class Number:
    """a + b phi, with exact comparisons for a fair-bit threshold."""
    a: int | Fraction
    b: int | Fraction = 0

    def __neg__(self):
        return Number(-self.a, -self.b)

    def __add__(self, other):
        return Number(self.a+other.a, self.b+other.b)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        t = self.b*other.b
        return Number(self.a*other.a+t, self.a*other.b+self.b*other.a+t)

    def __truediv__(self, other):
        denominator = other.a**2+other.a*other.b-other.b**2
        return self * Number(Fraction(other.a+other.b, denominator),
                             Fraction(-other.b, denominator))

    def negative(self):
        u, v = 2*self.a+self.b, self.b
        return (u if u*u > 5*v*v else v) < 0

    def __lt__(self, other):
        return (self-other).negative()

    def __abs__(self):
        return -self if self.negative() else self


ZERO, ONE, TWO = Number(0), Number(1), Number(2)
Z = Number(5, 5)
BASIS = (0, 1, 4)


def dot(x, y):
    return sum((a*b for a, b in zip(x, y, strict=True)), ZERO)


def cross(x, y):
    return tuple(x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3))


@cache
def native(q, v):
    return Number(*map(int, extension.native()[:, q, v]))


@cache
def twice(p, q):
    for _ in range(2):
        q = service.ends(p, service.odd(p, q))[1]
    return q


def advance(y, p):
    """Update all twelve public numerators by a signed reflection and a permutation."""
    return tuple(TWO*native(p, q)*y[p]/Z - y[twice(p, q)] for q in law.PORTS)


def history(v, references):
    y = tuple(native(q, v) for q in law.PORTS)
    for p in references:
        y = advance(y, p)
    return y


@cache
def frame():
    table = search.projections()
    cols = tuple(tuple(Number(*map(int, table[:, q, j])) for q in law.PORTS) for j in range(15))
    axes = tuple(tuple(col[q] for q in BASIS) for col in cols)
    base = next(block for block in combinations(range(15), 3)
                if dot(axes[block[0]], cross(axes[block[1]], axes[block[2]])) != ZERO)
    order = tuple(j for j in range(15) if j not in base) + base
    return cols, axes, order


@cache
def facets(start):
    _, axes, order = frame()
    lines = [axes[j] for j in order[start:]]
    planes = []
    for a, b in combinations(lines, 2):
        n = cross(a, b)
        width = sum((abs(dot(n, line)) for line in lines), ZERO)
        if width == ZERO:
            raise ValueError("Degenerate frame")
        planes.append((n, width))
    return planes


def support():
    """Check all facet inequalities against the full ball of unit responses."""
    tight = 0
    for n, width in facets(0):
        norm = sum((n[i]*n[j]*native(q, r) for i, q in enumerate(BASIS)
                    for j, r in enumerate(BASIS)), ZERO)
        slack = width*width-Z*norm
        if slack < ZERO:
            raise ValueError("Missing direction")
        tight += slack == ZERO
    return len(facets(0)), tight


def decompose(y):
    """Choose one bounded conditional sign mean per line, before the next request."""
    cols, axes, order = frame()
    residual = tuple(y[q] for q in BASIS)
    out = [ZERO]*15
    for step, j in enumerate(order[:-3]):
        lo, hi = -ONE, ONE
        for n, width in facets(step+1):
            center, scale = dot(n, residual), dot(n, axes[j])
            if scale == ZERO:
                if width < abs(center):
                    raise ValueError("Response outside the menu")
                continue
            if scale < ZERO:
                scale, center = -scale, -center
            lo, hi = max(lo, (center-width)/scale), min(hi, (center+width)/scale)
        if hi < lo:
            raise ValueError("No compatible sign")
        out[j] = (lo+hi)/TWO
        residual = tuple(a-out[j]*b for a, b in zip(residual, axes[j], strict=True))
    last = order[-3:]
    for i, j in enumerate(last):
        n = cross(axes[last[i-2]], axes[last[i-1]])
        out[j] = dot(residual, n)/dot(axes[j], n)
    if any(ONE < abs(a) for a in out) or tuple(dot(row, out) for row in zip(*cols)) != tuple(y):
        raise ValueError("Unrealizable response")
    return tuple(out)


def sample(mean, rng):
    """Resolve one sign, consuming a finite prefix almost surely under fair bits."""
    if abs(mean) > ONE:
        raise ValueError("Sign mean outside the interval")
    threshold = (mean+ONE)/TWO
    at, size = 0, 1
    while True:
        if not Number(at) < threshold*Number(size):
            return -1
        if not threshold*Number(size) < Number(at+1):
            return 1
        at = 2*at+rng.getrandbits(1)
        size *= 2


def compare(means, q, rng):
    line, bits = law.draw(rng, q)
    direction = 1 if bits & 1 else -1
    x = direction*sample(means[line], rng)
    y = direction*law.SIGN[q][line]
    return x, y, x*y


if __name__ == "__main__":
    print("Facets checked and tight:", support())
    for k in (1, 2, 5, 10, 20, 50):
        y = history(9, (0, 1)*k)
        means = decompose(y)
        print(k, y[9]/Z, len(set(means)))

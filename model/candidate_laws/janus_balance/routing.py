"""Exact stationary second-hand contrasts using only the opening axis choices."""

from functools import cache
from itertools import product

from . import joint, menu, rate
from .exact import Q, ROOT


def sums(count):
    """Signed sums of count projections after rescaling by sqrt(5)."""
    return [(x, y) for x in range(-count, count+1)
            for y in range(abs(x)-count, count-abs(x)+1, 2)]


@cache
def possible():
    return frozenset(Q(35*x-75*y-10*z+30*w, 35*y-15*x+6*z-10*w)/60
                     for (x, y), (z, w) in product(sums(6), sums(15)))


def vectors(size, count):
    if not size:
        if count % 2 == 0:
            yield ()
        return
    for x in range(-count, count+1):
        for suffix in vectors(size-1, count-abs(x)):
            yield (x, *suffix)


@cache
def shifts():
    # Four times the rational coordinates of the six single-axis contributions
    # divided by the weight of one pair. The Gram entries have form I+M/sqrt(5).
    ports = menu.AXES
    m = [[int(5*menu.dot(i, j).b) for j in ports] for i in ports]
    out = {}
    for x in vectors(6, 6):
        shift = tuple(3*sum(a*b for a, b in zip(row, x))-5*c for row, c in zip(m, x))
        key = tuple(v % 4 for v in shift)
        out.setdefault(key, []).append((shift, x))
    return out


def reconstruct(counts):
    return tuple(sum(a*menu.dot(i, j) for a, i in zip(counts, menu.AXES, strict=True))
                 for j in menu.AXES)


def projection(x, y):
    return tuple((1-joint.DOUBLE)*a/6+joint.DOUBLE*b/15
                 for a, b in zip(reconstruct(x), reconstruct(y), strict=True))


def attainable(word):
    """Witness one routing for each positive contrast on this stationary ray."""
    top = rate.limit(word)[4]
    ratios = [top[i]/top[0] for i in menu.AXES]
    support = possible()
    for z in sorted(v for v in support if 0 < v <= ROOT*top[0]):
        if any(z*r not in support for r in ratios):
            continue
        target = tuple(z*r/ROOT for r in ratios)
        raw = tuple((60*v/joint.DOUBLE).a for v in target)
        if any(v.denominator != 1 for v in raw):
            continue
        values = tuple(map(int, raw))
        for shift, x in shifts().get(tuple(a % 4 for a in values), []):
            y = tuple((a-b)//4 for a, b in zip(values, shift))
            size = sum(map(abs, y))
            if size <= 15 and size % 2 and projection(x, y) == target:
                yield z, x, y
                break


if __name__ == "__main__":
    for w in ((0, 1, 4), (0, 1, 8)):
        rows = list(attainable(w))
        c, r2, _, _, top = rate.limit(w)
        bias = rate.required(c, rate.number((1+ROOT/5)/2))
        goal = bias*rate.number(ROOT*top[0])/rate.number(r2)**0.5
        print(w, len(rows), goal)
        for group in (lambda x: x < goal, lambda x: x > goal):
            z, x, y = min((row for row in rows if group(rate.number(row[0]))),
                          key=lambda row: abs(rate.number(row[0])-goal))
            print(z.coefficients(), x, y)

"""Learn adjacent bend comparisons from two-bend taps. No hand or chart input."""

from collections import Counter
from itertools import product

from ...unison_counterflow.node import Band
from ...unison_tally.meters import require
from ..interference.routes import ZERO, update

CELLS = ("00", "01", "10", "11")
MAX_ERROR = 0.2
UNIT = Band(-1, 1)


def cell(first, second):
    # At the first home, is the entry left or right of the common leg?
    # At the next, is the exit left or right of that same leg?
    x, y = first
    i, j = second
    require(x != y and i != j, "expected two bends")
    return f"{(x-y)%3-1}{(j-i)%3-1}"


def common(left, right):
    """Intersection of unions, without filling a gap between power assignments."""
    pairs = sorted((max(a.l, b.l), min(a.h, b.h)) for a, b in product(left, right))
    out = []
    for lo, hi in pairs:
        if hi < lo:
            continue
        if out and lo <= out[-1].h:
            out[-1] = Band(out[-1].l, max(hi, out[-1].h))
        else:
            out.append(Band(lo, hi))
    return out


def hull(parts):
    require(bool(parts), "empty fit")
    return Band(min(p.l for p in parts), max(p.h for p in parts))


def learn(pairs):
    """Four independent dot products. No reflection or normal constraint."""
    allowed = {k: [UNIT] for k in CELLS}
    counts = Counter()
    for k, eps, w in pairs:
        require(0 <= eps <= MAX_ERROR, "anchor")
        possible = [1 - 2 * (v + Band(-eps, eps)) for v in w]
        allowed[k] = common(allowed[k], possible)
        require(allowed[k], "no common dot product for " + k)
        counts[k] += 1
    require(set(counts) == set(CELLS), "incomplete direction calibration")
    a, b, c, d = [hull(allowed[k]) for k in CELLS]
    return allowed, dict(
        training=dict(counts),
        dots={k: [i.values() for i in v] for k, v in allowed.items()},
        determinant=(a * d - b * c).values(),
    )


def two(dots, error):
    return [(1 - d) / 2 + Band(-error, error) for d in dots]


def three(first, second, error):
    # u,v,w are the three unit turn axes. At fixed d=u.v, e=v.w,
    # w.(u + v cross u) is within sqrt(2(1-d²)(1-e²)) of de.
    out = []
    for d, e in product(first, second):
        center = (1 - d - e - d * e) / Band(8).root()
        span = ((1 - d * d) * (1 - e * e)).root() / 2
        radius = (span + error).h
        out.append(center + Band(-radius, radius))
    return common([UNIT], out)


def by_label(bends, error):
    q = ZERO
    for i, j in bends:
        q = update(q, i, j, "native")
    return [Band(q[0]) / Band(sum(x * x for x in q)).root() + Band(-error, error)]


def reversal(intervals):
    total = hull(intervals)
    if total.h < -0.25:
        return True
    if total.l > -0.25:
        return False
    return None

"""What can one home distinguish without forwarded copies?

All calculations are for the isolated alternating preparation under ideal draws.
The finite record ends after the twelfth receipt. No walk is continued past it.
"""

from collections import Counter
from fractions import Fraction
from math import sqrt

from . import reader
from .. import order
from ..motion.chart import links


def representatives(near):
    """Only rotations preserving the cyclic order of contacts."""
    frames = list(order.charts(near))
    remaining = set(range(3*len(near)))
    while remaining:
        first = min(remaining)
        h, k = divmod(first, 3)
        orbit = {3*f[h][0]+(k+f[h][1]) % 3 for f in frames}
        if not orbit <= remaining:
            raise ValueError("Orbits overlap")
        remaining -= orbit
        yield first, len(orbit)


def excursions(near, star, row):
    """Enumerate exterior trips between two publications in the observed set."""
    for x in near[row[-1]]:
        if x == row[-2]:
            continue
        extended = row+(x,)
        if x in star:
            yield extended
        elif len(extended) <= 11:
            yield from excursions(near, star, extended)


def weights(near, arrivals, row, start):
    """Marginal and joint path weights under a common uniform for each turn."""
    left = right = both = scale = 1
    for i, x in enumerate(row[1:-1], 1):
        turn = (near[x].index(row[i-1])-near[x].index(row[i+1])) % 3
        r = start+i
        if r == 1:
            if turn != (2 if x == arrivals[0][0] else 1):
                return 0, 0, 0, 1
            continue
        a, b = (3 if (x == path[r-2]) == (turn == 1) else 1 for path in arrivals)
        left *= a
        right *= b
        both *= min(a, b)
        scale *= 4
    return left, right, both, scale


def exposure(near, arrivals, star):
    """A witness of unequal laws and an upper bound on the two divergences."""
    change = Counter()
    unmatched = [Counter(), Counter()]
    for a in star:
        for b in near[a]:
            if b in star:
                continue
            for row in excursions(near, star, (a, b)):
                length = len(row)-1
                for start in range(12-length):
                    left, right, both, scale = weights(near, arrivals, row, start)
                    if left == right == both:
                        continue
                    key = (length, start, *row[:2], *row[-2:])
                    change[key] += Fraction(left-right, scale)
                    for counts, m in zip(unmatched, (left, right), strict=True):
                        counts[length] += Fraction(m-both, scale)
    costs = [sum(w/(6*(81**(length-1)-1)) for length, w in counts.items())
             for counts in unmatched]
    witness = min((k for k, v in change.items() if v),
                  key=lambda k: (k[0], -abs(change[k]), k), default=None)
    if not witness and any(costs):
        raise ValueError("Upper and lower tests leave an unresolved case")
    return witness, change[witness], costs


def classify(near, first):
    edges = links(near)
    arrivals = [[a//3 for (a,) in reader.path(edges, first, tag)] for tag in (-1, 1)]
    # Only receipts 1 through 11 produce new words. The opening comes from
    # the home at the other end of the first arriving contact.
    authors = {edges[first]//3, *arrivals[0][:11], *arrivals[1][:11]}
    for h in range(len(near)):
        star = {h, *near[h]}
        if authors & star:
            yield h, "direct", None, None, None
        else:
            key, delta, costs = exposure(near, arrivals, star)
            yield h, ("weak" if key else "equal"), key, delta, costs


def report(near, first):
    totals = Counter()
    worst = (0, None)
    for h, kind, key, delta, costs in classify(near, first):
        totals[kind] += 1
        if kind == "weak":
            gap = sum(sqrt(x/8) for x in costs)
            worst = max(worst, (gap, h))
    return dict(totals), worst


if __name__ == "__main__":
    from .. import law

    chart = law.network.levels()[1][0].across.tolist()
    for launch, count in representatives(chart):
        print(launch, count, report(chart, launch))

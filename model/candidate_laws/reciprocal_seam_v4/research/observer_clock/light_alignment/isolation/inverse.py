"""Two overlapping groups bound an unseen holding cost using pair prices alone."""

from fractions import Fraction
from itertools import combinations


def pair(i, j):
    return min(i, j), max(i, j)


def average(books, sites):
    """Average opposite preparations. Retain all price and sign uncertainty."""
    out = {}
    for i, j in combinations(sorted(sites), 2):
        a, b = books[i, j], books[j, i]
        if not (len(a) == len(b) == 2 and 0 < a[0] <= a[1] and 0 < b[0] <= b[1]):
            raise ValueError("Require calibrated positive pair prices")
        out[i, j] = tuple((Fraction(u)+Fraction(v))/2 for u, v in zip(a, b, strict=True))
    return out


def upper(prices, terms):
    """Collect common data before taking the worst endpoint of a linear form."""
    coeff = {}
    for i, j, factor in terms:
        if i != j:
            k = pair(i, j)
            coeff[k] = coeff.get(k, 0) + factor
    return sum(c*prices[k][int(c > 0)] for k, c in coeff.items())


def capacities(prices, sites):
    """Upper bound on each effective degree by disjoint voltage readings."""
    caps = dict.fromkeys(sites, 0)
    for i, j in combinations(sorted(sites), 2):
        floor = 0
        for k, l in combinations(sorted(sites-{i, j}), 2):
            terms = [(i, l, 1), (j, k, 1), (i, k, -1), (j, l, -1)]
            reverse = [(a, b, -c) for a, b, c in terms]
            floor = max(floor, -upper(prices, terms)/2, -upper(prices, reverse)/2)
        if floor <= 0:
            raise ValueError("No resolved transfer for a pair of sites")
        caps[i] += 1/floor
        caps[j] += 1/floor
    return caps


def excess(prices, sites, centre, neighbours, outside):
    """Upper bound on the outside voltage above the minimum away from the centre."""
    weights = {centre: 1, **dict.fromkeys(neighbours, Fraction(-1, len(neighbours)))}
    high = 0
    for other in sites-{centre}:
        # Contrast of -P s / 2. At 'outside' the imposed current is zero.
        terms = [(other, j, w) for j, w in weights.items()]
        terms.extend((outside, j, -w) for j, w in weights.items())
        high = max(high, upper(prices, terms)/2)
    return high


def bounds(stars, books):
    """Accept only the named groups and the intervals from the two orientations."""
    if len(stars) != 2 or any(a in row for a, row in stars.items()):
        raise ValueError("Supply two centres and their distinct neighbours")
    groups = [{a, *row} for a, row in stars.items()]
    joint = groups[0] & groups[1]
    if len(joint) != 1 or joint & stars.keys():
        raise ValueError("The groups must meet only at the tested neighbour")
    v, = joint
    sites = groups[0] | groups[1]
    prices = average(books, sites)
    cap = capacities(prices, sites)
    terms, bypass = {}, {}
    for a, neighbours in stars.items():
        for b in sorted(sites-neighbours-{a}):
            delta = excess(prices, sites, a, neighbours, b)
            # c_bv * m_v and c_ba / degree_b, respectively.
            terms[b] = len(neighbours)*cap[b]*delta
            bypass[a, b] = cap[a]*delta
    if set(terms) != sites-{v}:
        raise ValueError("Incomplete target cut")
    resistance = min(prices[pair(v, i)][1] for i in terms)
    return v, resistance*sum(terms.values()), bypass

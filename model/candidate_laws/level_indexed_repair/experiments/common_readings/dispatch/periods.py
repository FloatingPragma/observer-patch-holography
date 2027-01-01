"""Sharp interval-ratio bounds from two observers' complete receipt histories."""
from bisect import bisect_left
from collections import deque
from fractions import Fraction
from math import isqrt, lcm

# Maxima of whole enclosed intervals per enclosing interval. The verifier
# derives each value directly from stamp frontiers before comparing this table.
EXPECTED = {
    7: ("2", "3"),
    25: ("2", "5/4"),
    8: ("2", "3"),
    50: ("739/752", "2"),
    32: ("1202/1243", "155/103"),
    194: ("851/913", "447/244"),
    200: ("493/592", "561/233"),
    151: ("176/263", "41/12"),
    781: ("22/61", "329/54"),
}


def enclosures(outer, inner):
    """Maximize (last[j] - first[i])/(j-i), returning one attaining witness."""
    first = [bisect_left(inner, i) + 1 for i in range(1, len(outer) + 1)]
    ratio = Fraction(0)
    witness = None
    while True:
        p, q = ratio.numerator, ratio.denominator
        # Maximize the excess q(last[j]-first[i])-p(j-i) in one scan.
        best = 0
        prefix = None
        for j in range(2, len(outer) + 1):
            candidate = p * (j - 1) - q * first[j - 2]
            if prefix is None or candidate > prefix:
                prefix, i = candidate, j - 1
            excess = q * outer[j - 1] - p * j + prefix
            if excess > best:
                best = excess
                witness = i, first[i - 1], outer[j - 1], j
        if best == 0:
            return ratio, witness
        i, k, m, j = witness
        ratio = Fraction(m - k, j - i)


def witness_dates(a, b, ab, ba):
    """Build integer dates within 0.0001 of the sharp factor F."""
    precision = 10_000
    product = ab * ba
    factor = Fraction(isqrt(precision**2 * product.numerator // product.denominator) + 1,
                      precision)
    assert (factor - Fraction(1, precision))**2 <= product < factor**2
    # Choose the midpoint of the open interval for the lower step at B.
    relative = (ba / factor + factor / ab) / 2
    limits = (Fraction(1), factor, relative, factor * relative)
    scale = 4 * lcm(*(q.denominator for q in limits))
    low_a, high_a, low_b, high_b = [int(q * scale) for q in limits]
    assert ab * low_b < high_a and ba * low_a < high_b

    # Every edge (u,v,w) requires date[v] >= date[u]+w. The two unit
    # margins on a crossing cycle fit inside the scaled strict slack.
    count = len(a) + len(b)
    edges = [[] for _ in range(count)]
    for stamps, offset, other, low, high in (
        (a, 0, len(a), low_a, high_a),
        (b, len(a), 0, low_b, high_b),
    ):
        for i, stamp in enumerate(stamps):
            u = offset + i
            if i:
                edges[u - 1].append((u, low))
                edges[u].append((u - 1, -high))
            if stamp and (not i or stamp != stamps[i - 1]):
                edges[other + stamp - 1].append((u, 1))

    # The order of this queue only accelerates the construction. Check every
    # step and every reported stamp again from the two resulting calendars.
    queue = deque(sorted(range(count), key=lambda u:
                         u + a[u] if u < len(a) else u - len(a) + b[u - len(a)]))
    queued = [True] * count
    dates = [0] * count
    updates = [0] * count
    while queue:
        u = queue.popleft()
        queued[u] = False
        for v, bound in edges[u]:
            lower = dates[u] + bound
            if lower > dates[v]:
                dates[v] = lower
                if not queued[v]:
                    updates[v] += 1
                    assert updates[v] <= count
                    queue.append(v)
                    queued[v] = True
    clock_a, clock_b = dates[:len(a)], dates[len(a):]
    for stamps, clock, peer, low, high in (
        (a, clock_a, clock_b, low_a, high_a),
        (b, clock_b, clock_a, low_b, high_b),
    ):
        assert all(low <= y - x <= high for x, y in zip(clock, clock[1:]))
        assert all(s == 0 or peer[s - 1] < clock[i] for i, s in enumerate(stamps))
        assert Fraction(high, low) == factor
    return factor, clock_a, clock_b


def check(front):
    assert set(front) == set(EXPECTED)
    for partner, expected in EXPECTED.items():
        a, b = (list(map(int, words)) for words in front[partner])
        for stamps, peer in ((a, b), (b, a)):
            assert all(x <= y for x, y in zip(stamps, stamps[1:]))
            assert all(0 <= s <= len(peer) and (not s or peer[s - 1] < i)
                       for i, s in enumerate(stamps, 1))
        ab, outward = enclosures(a, b)
        ba, inward = enclosures(b, a)
        assert (str(ab), str(ba)) == expected
        factor, _, _ = witness_dates(a, b, ab, ba)
        print("Ada and", partner, "sharp F² threshold", ab * ba, "enclosures",
              outward, inward, "rational witness F", factor)


if __name__ == "__main__":
    raise SystemExit("Pass the replayed stamp histories to check(front) from the dispatch reader.")

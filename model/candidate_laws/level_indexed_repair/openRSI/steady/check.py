"""Exact checks for README.md and PROOFS.md. Standard library only.

Run python3 -IBS check.py. Every bound on S(w) uses integer and rational arithmetic.
The run python3 -IBS check.py 11 also treats all words over three letters with N = 11.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, gcd, lcm, sqrt
from sys import argv


def intervals(w):
    """All (i, j, letter) with consecutive occurrences of the letter at positions i < j."""
    last, out = {}, []
    for j, c in enumerate(w):
        if c in last:
            out.append((last[c], j, c))
        last[c] = j
    return out


def ratio(w, x, y):
    """R_xy, the largest u/v with u consecutive x-intervals covered by v consecutive y-intervals."""
    before, count, u, v = [], 0, 0, 1
    for c in w:
        count += c == x
        if c == y:
            for n, b in enumerate(reversed(before), 1):
                if (count - b - 1) * v > u * n:
                    u, v = count - b - 1, n
            before.append(count)
    return Q(u, v)


def products(w):
    """R_xy R_yx for all pairs. The pair is steady exactly if the product is at most 1."""
    return [ratio(w, x, y) * ratio(w, y, x) for x, y in combinations(sorted(set(w)), 2)]


def keep(w, letters):
    return [c for c in w if c in letters]


def times(w, r, x):
    """Times for given integer lengths, or the coefficients of a cycle of negative weight.

    x[0] is the least gap between successive events, x[1], x[2], ... belong to the letters.
    An interval of a letter must lie between x and r x. With r = p/q all lengths are
    multiplied by q."""
    number = {c: i for i, c in enumerate(sorted(set(w)), 1)}
    n, p, q = len(w), r.numerator, r.denominator
    right, left = [[] for _ in w], [[] for _ in w]
    for i in range(n - 1):
        left[i].append((i + 1, 0, -q))
    for i, j, c in intervals(w):
        right[j].append((i, number[c], p))
        left[i].append((j, number[c], -q))
    t, via = [0] * n, [None] * n
    while True:
        moved = False
        for arcs, order in ((right, range(n)), (left, range(n - 1, -1, -1))):
            for b in order:
                for a, k, m in arcs[b]:
                    if t[a] + m * x[k] < t[b]:
                        t[b], via[b], moved = t[a] + m * x[k], (a, k, m), True
        if not moved:
            for b in range(n):
                assert all(t[b] - t[a] <= m * x[k] for a, k, m in left[b] + right[b])
            return t, None
        mark = [None] * n
        for start in range(n):
            v = start
            while v is not None and mark[v] is None:
                mark[v] = start
                v = via[v][0] if via[v] else None
            if v is not None and mark[v] == start:
                cycle, u = [0] * len(x), v
                while True:
                    u, k, m = via[u]
                    cycle[k] += m
                    if u == v:
                        break
                assert sum(c * y for c, y in zip(cycle, x)) < 0
                return None, cycle


def feasible(w, r, strict=False):
    """Positive lengths with times for the spread r, or None if there are none. Exact.

    The cone contains all lengths that pass the cycles found so far and is stored by its
    extreme rays. A cycle of negative weight cuts off the lengths just tried. With strict
    the gap between successive events must be positive as well."""
    r, dim = Q(r), len(set(w)) + 1
    unit = [tuple(int(i == j) for j in range(dim)) for i in range(dim)]
    first = 0 if strict else 1
    cone, planes = unit[first:], list(unit)
    while True:
        scale = lcm(*(sum(v) for v in cone))
        x = [sum(v[i] * (scale // sum(v)) for v in cone) for i in range(dim)]
        if min(x[first:]) <= 0:
            return None
        cycle = times(w, r, x)[1]
        if cycle is None:
            return x
        planes.append(cycle)
        value = {v: sum(a * b for a, b in zip(cycle, v)) for v in cone}
        new = {v for v in cone if value[v] >= 0}
        for u, v in product(cone, cone):
            if value[u] > 0 > value[v]:
                ray = [value[u] * b - value[v] * a for a, b in zip(u, v)]
                new.add(tuple(a // gcd(*ray) for a in ray))
        zero = {v: {i for i, h in enumerate(planes) if not sum(a * b for a, b in zip(h, v))}
                for v in new}
        cone = [v for v in new if not any(u != v and zero[v] <= zero[u] for u in new)]


def spread(w, top, steps):
    """Rational lo < hi with lo <= S(w) <= hi."""
    lo, hi = Q(1), Q(top)
    assert not feasible(w, lo) and feasible(w, hi)
    for _ in range(steps):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if feasible(w, mid) else (mid, hi)
    return lo, hi


def large(K, q, k, n):
    """The word E_{K,q}(k,n) of Theorem 1."""
    g = K - q
    U, Z = ["U%d" % i for i in range(g + 1)], ["Z%d" % i for i in range(1, q)]
    w = [U[0]] + [c for c in U[1:] for _ in range(k)] + U[g - 1:0:-1] + [U[0]]
    for a, b in zip(Z, [U[g]] + Z):
        w += [a] * n + [b]
    w += [U[0], Z[-1]]
    assert len(w) == g * k + g + 3 + (q - 1) * (n + 1)
    return w


def two_letters():
    """Lemma 6 on all words over two letters with at most nine positions."""
    steady = periodic = 0
    for n in range(2, 10):
        for w in product("AB", repeat=n):
            if len(set(w)) == 2 and w[0] == "A":
                p = products(w)[0]
                assert (p <= 1) == bool(feasible(w, 1))
                assert (p < 1) == bool(feasible(w, 1, strict=True))
                steady, periodic = steady + (p <= 1), periodic + (p < 1)
    print("two letters: %d words steady, %d of them exactly periodic" % (steady, periodic))


def example():
    """ABBCCAABBC. Pairs are steady, and S = 2."""
    w, eps = "ABBCCAABBC", Q(1, 10 ** 30)
    assert products(w) == [1, 1, 1]
    inside = {(1, 6): [(2, 3), (4, 5)], (3, 8): [(4, 5), (6, 7)], (5, 10): [(6, 7), (8, 9)]}
    found = {(i + 1, j + 1): c for i, j, c in intervals(w)}
    for (i, j), short in inside.items():
        (a, b), (c, d) = short
        assert i < a < b < c < d < j
        assert {found[i, j], found[a, b], found[c, d]} == set("ABC")
    assert feasible(w, 2)
    # Control. A spread below 2 must fail, and each pair alone must pass.
    assert not feasible(w, 2 - eps)
    assert all(feasible(keep(w, s), 1) for s in ("AB", "AC", "BC"))
    print("ABBCCAABBC: every pair steady, S = 2, and 2 - 1e-30 is infeasible")


def short_words(limit):
    """All pairwise steady words over three letters with at most limit positions."""
    def shape(w):
        names = {}
        return tuple(names.setdefault(c, len(names)) for c in w)

    def last_fits(w):
        return all(ratio(w, w[-1], c) * ratio(w, c, w[-1]) <= 1 for c in {0, 1, 2} - {w[-1]})

    eps, level = Q(1, 10 ** 30), [(0,)]
    # Rational numbers just below and at or above the maximum of S. The second list is for
    # words in which any two letters are exactly periodic together.
    steady = {9: (Q("1.618"), Q("1.6181")), 10: (2 - eps, Q(2)), 11: (2 - eps, Q(2))}
    periodic = {10: (Q("1.1914"), Q("1.1915")), 11: (Q("1.4756"), Q("1.4757"))}
    largest = {9: ["ABBCCAABC", "ABBCCAACB"], 10: ["ABBCCAABBC"]}
    for n in range(2, limit + 1):
        longer = (w + (c,) for w in level for c in range(min(max(w) + 2, 3)))
        level = [w for w in longer if last_fits(w)]
        words = [w for w in level if max(w) == 2 and w <= shape(w[::-1])]
        exact = [w for w in words if max(products(w)) < 1]
        for some, bounds in ((words, steady), (exact, periodic)):
            low, top = bounds.get(n, (None, 1 + eps))
            # A word that is feasible for low is feasible for top as well.
            above = [w for w in some if not (low and feasible(w, low))]
            assert all(feasible(w, top) for w in above)
            if low:
                best = ["".join("ABC"[c] for c in w) for w in above]
                assert best and (some is exact or best == largest.get(n, best))
    for w in largest[9]:
        lo, hi = spread(w, 2, 40)
        assert lo * lo - lo - 1 <= 0 <= hi * hi - hi - 1
    print("three letters: all words with N <= %d, maximum of S as stated in PROOFS.md" % limit)


def large_words():
    """Theorem 1: any q letters exactly periodic, and the spread of all letters."""
    print(" K q    k   n    N     S        (N/g)^(g/(g+1))")
    for K, q, k, n in ((3, 2, 10, 8), (3, 2, 30, 15), (3, 2, 75, 40), (4, 2, 12, 15),
                       (4, 3, 20, 12), (4, 3, 40, 27), (5, 3, 8, 10)):
        w, g = large(K, q, k, n), K - q
        N = len(w)
        for s in combinations(sorted(set(w)), q):
            assert feasible(keep(w, s), 1, strict=True)
        # One more copy of the last letter changes nothing in the two lemmas.
        assert all(feasible(keep(w + w[-1:], s), 1, strict=True)
                   for s in combinations(sorted(set(w)), q))
        lo, hi = spread(w, 2 * ceil((N / g) ** (g / (g + 1))), 20)

        def left(r):
            return r ** (g + 1) * sum((r / (n - 1)) ** i for i in range(q))

        assert left(hi) >= k ** (g - 1) * (k - 1)
        if g == 1:
            assert left(lo) <= k - 1
        if K == 3:
            assert lo <= sqrt(N) + 6 * N ** 0.4
        print("%2d %d %4d %3d %4d   %.5f  %.5f" % (K, q, k, n, N, lo, (N / g) ** (g / (g + 1))))


def lower_bound():
    """Theorem 3: the numbers n and k of the proof for 17 <= N <= 20000."""
    for N in range(17, 20001):
        r = sqrt(N) - N ** 0.25 - 1
        n = 1 + ceil(r if N <= 80 else N ** 0.75 - 1e-9)
        k = N - 5 - n
        assert k >= 2 and n >= 2 and r * r * (1 + r / (n - 1)) < k - 1 - 1e-6
    print("lower bound sqrt(N) - N^(1/4) - 1: numbers of the proof work for 17 <= N <= 20000")


def balanced(u):
    """Letter counts of factors of equal length differ by at most one."""
    for size in range(1, len(u)):
        counts = [u[i:i + size].count(u[0]) for i in range(len(u) - size + 1)]
        if max(counts) - min(counts) > 1:
            return False
    return True


def complete_progressions():
    """Proposition 5: a word for the order K in (a), and two words for (b)."""
    for K in (3, 4, 6, 9):
        u = "ABCDEFGHI"[:K]
        w = u[0] + "".join(c + c for c in u[1:]) + "".join(c + c for c in u[:-1]) + u[-1]
        assert len(w) == 4 * K - 2 and set(products(w)) == {1}
        assert feasible(w, K - 1) and not feasible(w, K - 1 - Q(1, 10 ** 30))
    f, g = "0", "01"
    while len(g) < 60:
        f, g = g, g + f
    for w, low, top in (("".join({"0": "0012", "1": "01"}[c] for c in g)[:60], "1.041", "1.042"),
                        ("ECBBFGDAECBDGACBFAEDCBGBAEDFCGBAEDFCBADCGB", "1.260", "1.261")):
        assert all(balanced(keep(w, s)) for s in combinations(sorted(set(w)), 2))
        assert feasible(w, Q(top)) and not feasible(w, Q(low))
        print("1-balanced pairs, %d letters, N = %d: S between %s and %s"
              % (len(set(w)), len(w), low, top))


def control():
    """Without steady pairs the upper bound of Theorem 3 is false."""
    k = 100
    w = "A" + "B" * k + "A" * k + "B"
    N, bound = len(w), sqrt(2 * k + 2) + 6 * (2 * k + 2) ** 0.4
    assert products(w) == [(k - 1) ** 2]
    assert feasible(w, k - 1) and not feasible(w, k - 1 - Q(1, 10 ** 30)) and k - 1 > bound
    assert not feasible(w, ceil(bound))
    print("control, condition dropped: N = %d, S = %d exceeds the bound %.1f" % (N, k - 1, bound))


if __name__ == "__main__":
    two_letters()
    example()
    short_words(int(argv[1]) if len(argv) > 1 else 10)
    large_words()
    lower_bound()
    complete_progressions()
    control()
    print("all checks passed")

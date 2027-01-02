"""Replay SUPPLIER_DATES.md using signed matches, with no service dates."""

from fractions import Fraction
from functools import cache
from itertools import pairwise
from pathlib import Path
from runpy import run_path

F = run_path(str(Path(__file__).resolve().with_name("fixed_suppliers.py")))
S, T, L, R, U = F["A"]["FIXED"]
K, AC, BC = F["K"], F["AC"], F["BC"]


def plus(a, b, c=1):
    result = a.copy()
    for key, value in b.items():
        z = result.get(key, 0) + c * value
        if z:
            result[key] = z
        else:
            result.pop(key, None)
    return result


def span(rows):
    # Sparse exact elimination. A nonzero remainder has a free leading variable.
    pivots = {}

    def reduce(row):
        while row:
            key = max(row)
            if key not in pivots:
                break
            row = plus(row, pivots[key], -row[key])
        return row

    for row in sorted(rows, key=len):
        r = reduce(row)
        if r:
            pivot = r[max(r)]
            pivots[max(r)] = {key: Fraction(v, pivot) for key, v in r.items()}
    return reduce


def dates(w, m, arm, *, indexed=False, filled=None, triples=30, free=False):
    pilot = {
        i: 2 * (k // 3)
        for k, i in enumerate(i for i, x in enumerate(w[K]) if x % 8 < 3)
    }
    assert len(pilot) == 3 * triples
    if filled is None:
        filled = {arm} if indexed else {arm, L}
    vacant = F["A"]["NEAR"] - set(filled)

    @cache
    def at(u, i):
        # Witness in half turns, and coefficients of arbitrary directed toll changes.
        if (u, i) in m:
            v, j = m[u, i]
            t, row = at(v, j)
            return t + 1, plus(row, {(v, u): 1})
        if u == K:
            # For the free pilot, (-1,j) is the deviation at triple j+1.
            # Only the origin of this book has been fixed.
            tick = pilot[i] // 2
            return pilot[i], {(-1, tick): 1} if free and tick else {}
        assert i > 0
        return at(u, i - 1)

    rows = []
    tied = []
    for u, word in w.items():
        assert all(((u, i) in m) == (x % 8 >= 3) for i, x in enumerate(word))
        for i in range(1, len(word)):
            t, a = at(u, i - 1)
            s, b = at(u, i)
            blocked = u in vacant and i == 1
            if blocked:
                assert (u, 0) in m and (u, 1) in m
            elif (u, i - 1) in m or (u, i) not in m and u != K:
                assert s == t
            elif (u, i) in m:
                assert s > t
            assert s >= t
            if s == t:
                r = plus(a, b, -1)
                if r:
                    (tied if blocked else rows).append(((u, i) if indexed else u, r))
    return at, rows, tied


def probe(w, m, arm):
    at, rows, tied = dates(w, m, arm)
    ac = arm == AC
    a, b = at(S, 4), at(T, 3)
    assert (a[0], b[0]) == ((37, 39) if ac else (41, 39))
    tests = {"launch": plus(a[1], b[1], -1)}
    totals = []
    for u in (L, R, U):
        hits = []
        for src, bit, j in [(S, 128, 4), (T, 16, 3)]:
            path = F["ROUTES"][src, u]
            tick = {v: F["M"]["first"](w, v, bit) for v in path[1:]}
            wait = 0
            co = {}
            for v, y in pairwise(path):
                home, k = m[y, tick[y]]
                assert home == v
                if v == src:
                    assert k == j
                    continue
                i = tick[v]
                assert i < k
                t, x = at(v, i)
                s, z = at(v, k)
                wait += s - t
                co = plus(co, plus(z, x, -1))
                if v == 4646 and u == R:
                    assert src == T and s - t == (2 if ac else 4)
                    tests["4646"] = plus(z, x, -1)
            t, x = at(u, tick[u])
            assert t - at(src, j)[0] == len(path) - 1 + wait
            assert wait % 2 == 0
            tests[src, u] = co
            hits.append((t, x, wait // 2))
        (s, x, ws), (t, y, wt) = hits
        gap = (s - t) // 2
        assert s - t == 2 * gap and gap == (-1 if ac == (u != R) else 1)
        assert gap - (a[0] - b[0]) // 2 - ws + wt == (2 if u == R else -1)
        tests[u] = plus(x, y, -1)
        totals.append((gap, ws, wt))
    assert totals == (
        [(-1, 4, 3), (1, 3, 3), (-1, 5, 4)]
        if ac
        else [(1, 4, 3), (-1, 1, 5), (1, 4, 3)]
    )
    return tests, rows, tied, totals


def check():
    records = F["check"]()
    full = []
    all_tests = []
    for rev in (False, True):
        pairs = []
        rows = []
        ties = []
        for arm in (AC, BC):
            w, m, _ = records[rev, arm]
            tests, r, t, totals = probe(w, m, arm)
            print("reverse", rev, "arm", arm, "(S-T, S wait, T wait)", totals)
            single = span(row for u, row in r if u not in (L, R, U))
            assert all(not single(tests[k]) for k in (L, R, "4646"))
            rows.extend(row for u, row in r)
            ties.extend(row for u, row in t)
            pairs.append(tests)
        a, b = pairs
        joint = span(rows)
        full.extend(rows + ties)
        all_tests.extend(pairs)
        for k in a:
            assert not joint(plus(a[k], b[k], -1))
            for p in pairs:
                if k in (L, R, "4646", (S, R)):
                    assert not joint(p[k])
    all_ties = span(full)
    for p in all_tests:
        for k in p:
            if k not in (L, R, "4646", (S, R)):
                assert all_ties(p[k])
    return True


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()

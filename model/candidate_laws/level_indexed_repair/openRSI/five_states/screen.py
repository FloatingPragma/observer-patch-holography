"""Enumerate possible five-state counterexamples to the 4/11 bound.

H[i] is the maximizing state for suffix i. Z[i,j] is the witness
for a collision of the first six suffixes at positions i and j.
"""

from functools import lru_cache
from itertools import combinations, product


def dc(w):
    return next(j for j in range(1, len(w) + 1) if w[j:] in w[:-1])


def words(d):
    """Shortest obstructions up to complement, by the paired-state bound."""
    q = ["0"]
    for _ in range(2, d * d + 2):
        nextq = []
        for w in q:
            for bit in "01":
                u = w + bit
                if dc(u) <= d:
                    nextq.append(u)
                elif dc(u[1:]) <= d:
                    yield u
        q = nextq


@lru_cache(None)
def diff(w, i, j):
    return next((r for r, (x, y) in enumerate(zip(w[i:], w[j:])) if x != y), None)


def early(w, i, j):
    r = diff(w, i, j)
    return r is not None and r < j - i


def owners(w, d, H=()):
    """Restricted-growth strings identify relabelings, including spare states."""
    j = len(H)
    if j == len(w):
        yield H
        return
    for u in range(min(d, max(H, default=-1) + 2)):
        if j <= d and H.count(u) >= 2:
            continue
        if any(v == u and early(w, i, j) for i, v in enumerate(H)):
            continue
        yield from owners(w, d, H + (u,))


def qualifies(w, i, j, s):
    r = diff(w, j, s)
    if r is None:
        return True
    return diff(w, 2 * j - i, s) is None and not (
        (s > j and r < s - j) or (s < i and r < i - s)
    )


def generic(w, d, H):
    """The last-index, witness and full-ownership tests from four_states."""
    D = d + 1
    pairs = [(i, j) for i, j in combinations(range(D), 2) if H[i] == H[j]]
    end = max(j for i, j in pairs)
    if any(j + diff(w, i, j) < end for i, j in pairs):
        return
    choices = []
    for i, j in pairs:
        choices.append(
            [
                z
                for z in range(d)
                if z != H[i]
                and H[:D].count(z) < 2
                and all(qualifies(w, i, j, s) for s, v in enumerate(H) if z == v)
            ]
        )
    for zs in product(*choices):
        if any(
            z1 == z2
            and all(
                diff(w, s, t) is not None
                for s in (j, 2 * j - i)
                for t in (b, 2 * b - a)
            )
            for ((i, j), z1), ((a, b), z2) in combinations(zip(pairs, zs), 2)
        ):
            continue
        if len(pairs) == 1:
            i, j = pairs[0]
            s = H.index(zs[0])
            ell = s + j - i
            if i < s < j and w[s] != w[j] and ell < D and early(w, s, ell):
                continue
            if j == i + 1 and j + 2 < D and s == j + 1 and w[s] != w[s + 1]:
                continue
        yield dict(zip(pairs, zs))


def trial(d, extra=lambda *a: True):
    for w in words(d):
        for H in owners(w, d):
            for Z in generic(w, d, H):
                if extra(w, d, H, Z):
                    yield w, H, Z


def scores(w, d, H, Z):
    """Propagate scores whose supporting state is forced."""
    # A claim (S,b) at z means sum(q_s(z), s in S)> b/11.
    state = [[((s,), 4) for s, x in enumerate(H) if x == z] for z in range(d)]
    tests = []

    def disjoint(S, T):
        return all(diff(w, s, t) is not None for s in S for t in T)

    def menu(i, j, u, v, requirement, z):
        existing = state[z]
        outside = [(S, n) for S, n in existing if disjoint(S, (u, v))]
        tax = max([0] + [n for S, n in outside])
        for (S, n), (T, m) in combinations(outside, 2):
            if disjoint(S, T):
                tax = max(tax, n + m)
        if requirement == "sum":
            return [] if tax >= 3 else [((u, v), 8)]
        if tax >= 4 or any(
            H[s] == z
            and (
                early(w, u, s)
                or (s < i and diff(w, s, u) is not None and diff(w, s, u) < i - s)
            )
            for s in range(len(w))
        ):
            return []
        if requirement == "high":
            return [] if tax >= 3 else [((u, v), 8), ((u,), 3)]
        if (
            tax >= 3
            and u < j
            and any(len(S) == 1 and w[S[0]] != w[u] for S, n in outside)
        ):
            return []
        return [((u, v), 7), ((u,), 4 if tax >= 3 else 3)]

    for (i, j), a in Z.items():
        state[a].extend([((j,), 3), ((j, 2 * j - i), 7)])
        early_owner = [s for s in range(j) if H[s] == a and early(w, s, j)]
        if early_owner and any(start >= j for start, _ in Z):
            return False
        for r in range(1, diff(w, i, j) + 1):
            u = i + r
            v = j + r
            tests.append((i, j, u, v, "sum", range(d)))
            if u <= j:
                tests.append((i, j, u, v, "shift", [a] if u == j else range(d)))
            if early_owner and u <= max(early_owner):
                tests.append((i, j, u, v, "high", range(d)))
    while True:
        remaining = []
        for i, j, u, v, requirement, domain in tests:
            options = {z: menu(i, j, u, v, requirement, z) for z in domain}
            options = {z: a for z, a in options.items() if a}
            if not options:
                return False
            if (
                requirement == "sum"
                and u <= j
                and early(w, i, u)
                and list(options) == [H[i]]
            ):
                return False
            if len(options) == 1:
                z, a = next(iter(options.items()))
                state[z].extend(a)
            else:
                remaining.append((i, j, u, v, requirement, list(options)))
        if len(remaining) == len(tests):
            break
        tests = remaining
    for claims in state:
        for (S, n), (T, m) in combinations(claims, 2):
            if n + m >= 11 and disjoint(S, T):
                return False
    return True


def run_test(w, d, H, Z):
    """Apply the third shift and the two terminal cases of the run test."""
    if len(Z) != 1:
        return True
    (((i, j), z),) = Z.items()
    if j != i + 1 or H.index(z) != j + 1:
        return True
    if j + 3 < d + 1 and w[j + 1] == w[j + 2] != w[j + 3]:
        return False
    k = j + 1
    if j + 3 >= d + 1 and any(
        diff(w, s, m) is None or diff(w, s, m) >= k - s
        for s in range(i)
        for m in (j, k)
    ):
        return True
    if j + 2 == d + 1:
        ell = k + 1
        if any(diff(w, s, ell) is None for s in (i, j, k)):
            return True
        for s in range(i):
            a = diff(w, s, k)
            if a is None or a >= j - s:
                return True
            if a >= i - s and diff(w, s, ell) is None:
                return True
        return False
    if j + 3 == d + 1 and w[j + 1] == w[j + 2] != w[j + 3]:
        if all(w[s] != w[i] for s in range(i)):
            return False
    return True


def high(w, d, H, Z):
    """Look for simultaneous witnesses when an early owner forces M_j > 1/2."""
    for (i, j), z in Z.items():
        good = [
            s for s, v in enumerate(H[: d + 1]) if v == z and s < j and early(w, s, j)
        ]
        if not good:
            continue
        if any(a >= j for a, _ in Z):
            return False
        s = max(good)
        if s <= i:
            continue
        req = []
        for u in range(i + 1, s + 1):
            b = u + j - i
            opt = []
            for v in range(d):
                if any(
                    not qualifies_shift(w, i, u, b, t)
                    for t, o in enumerate(H)
                    if o == v
                ):
                    continue
                if any(
                    v == m
                    and diff(w, ell, u) is not None
                    and diff(w, ell, b) is not None
                    for (k, ell), m in Z.items()
                ):
                    continue
                opt.append(v)
            req.append((u, b, opt))
        if not any(
            all(
                v1 != v2 or diff(w, q, a) is None or diff(w, q, b) is None
                for (a, b, opts), v1, (q, _, _), v2 in (
                    (m, mv, n, nv) for m, mv in zip(req, c) for n, nv in zip(req, c)
                )
            )
            for c in product(*(opts for a, b, opts in req))
        ):
            return False
    return True


def qualifies_shift(w, i, u, b, s):
    r = diff(w, u, s)
    if r is None:
        return True
    return diff(w, b, s) is None and not (s > u and r < s - u or s < i and r < i - s)


def remaining():
    """Yield full triples before projecting to the final hand cases."""
    for w, h, Z in trial(5, scores):
        if w != "000001" and high(w, 5, h, Z) and run_test(w, 5, h, Z):
            yield w, h, Z


# Witness digits follow collision pairs in lexicographic order.
EXPECTED = {
    ("00010100", "012324"): {"1"},
    ("00100101", "012013"): {"44"},
    ("00100101", "012034"): {"1", "3"},
    ("00101110", "012133"): {"44"},
    ("01001000", "012013"): {"24", "44"},
    ("01001000", "012034"): {"2"},
    ("01010001", "010122"): {"344", "433"},
    ("01010001", "012133"): {"44"},
    ("0101011", "010123"): {"24"},
    ("0101011", "010234"): {"3"},
    ("0101100", "010223"): {"44"},
    ("01011110", "010223"): {"43", "44"},
    ("011101111", "012203"): {"44"},
}


def check():
    from fractions import Fraction
    from math import comb
    from pathlib import Path
    from runpy import run_path

    run_path(str(Path(__file__).with_name("positive.py")))["check"]()
    allwords = list(words(5))
    assert len(allwords) == len(set(allwords)) == 44
    assert all(dc(w) == 6 and max(dc(w[1:]), dc(w[:-1])) <= 5 for w in allwords)
    assert "000001" in allwords
    tick = max(
        comb(k + m - 1, m) * Fraction(k**k * m**m, (k + m) ** (k + m))
        for k in range(1, 6)
        for m in range(1, 7 - k)
    )
    assert tick == Fraction(5, 6) ** 6 < Fraction(4, 11)
    print("Factors up to complement", len(allwords), "single-tick bound", tick)

    rows = list(remaining())
    assert len(rows) == 42 and len({(w, H) for w, H, Z in rows}) == 37
    projected = {}
    for w, H, Z in rows:
        pairs = [(i, j) for i, j in combinations(range(6), 2) if H[i] == H[j]]
        assert sorted(Z) == pairs
        key = w, "".join(map(str, H[:6]))
        projected.setdefault(key, set()).add("".join(str(Z[pair]) for pair in pairs))
    assert projected == EXPECTED
    print("Full assignments with witnesses", len(rows))
    print("Word      Owners Witnesses")
    for (word, owners), marks in sorted(projected.items()):
        print(f"{word:9} {owners} {', '.join(sorted(marks))}")
    print(
        "Checked 13 ownership patterns and 17 witness choices for the final inequalities."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()

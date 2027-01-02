"""Audit the five-state reduction using streams, partitions and simultaneous witnesses."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
from pathlib import Path
from runpy import run_path


def obstructions():
    """All length-26 deterministic streams, padding shorter paths to five states."""
    streams = set()
    for w in map("".join, product("01", repeat=5)):
        for j in range(5):
            streams.add((w + w[j:] * 21)[:26])
    for n in range(6, 27):
        shorter = {s[: n - 1] for s in streams}
        longer = {s[:n] for s in streams}
        for w in shorter:
            if w[0] == "0":
                for b in "01":
                    if w[1:] + b in shorter and w + b not in longer:
                        yield w + b


def collect(w):
    ends = [w[i:] for i in range(len(w))]
    n = len(w)
    # First prefix length separating two words. Use n+1 for compatible words.
    sep = [
        [
            next(
                (k for k in range(1, min(len(a), len(b)) + 1) if a[:k] != b[:k]), n + 1
            )
            for a in ends
        ]
        for b in ends
    ]

    def separate(left, right):
        return all(sep[i][j] <= n for i in left for j in right)

    def partitions(unused, groups):
        if not unused:
            yield groups
            return
        a = min(unused)
        free = sorted(j for j in unused if j > a and sep[a][j] > j - a)
        for k in range(len(free) + 1):
            for friends in combinations(free, k):
                block = (a, *friends)
                if sum(i < 6 for i in block) > 2:
                    continue
                if any(sep[b][c] <= c - b for b, c in combinations(friends, 2)):
                    continue
                if len(groups) == 4 and len(unused) > len(block):
                    continue
                yield from partitions(unused.difference(block), groups + [block])

    def compatible(u, v, i, state):
        for a in state:
            if sep[u][a] <= max(a - u, i - a) or separate((a,), (u, v)):
                return False
        return True

    def fits_run(i, j, z, owners):
        if j != i + 1 or j == 5 or owners[j + 1] != z:
            return True
        k = j + 1
        if j <= 3 and w[k] != w[k + 1]:
            return False
        if j <= 2:
            return w[k + 1] == w[k + 2]
        if not all(max(sep[s][j], sep[s][k]) <= k - s for s in range(i)):
            return True
        if j == 3:
            return w[k + 1] == w[k + 2] or w[i] in w[:i]
        if any(sep[s][6] > n for s in (i, j, k)):
            return True
        return any(
            sep[s][k] > j - s or (sep[s][k] > i - s and sep[s][6] > n) for s in range(i)
        )

    def fit(groups, owners, marks):
        tests = []
        for (i, j), z in marks.items():
            last = max([i] + [s for s in groups[z] if sep[s][j] <= j - s])
            if last > i and any(start >= j for start, _ in marks):
                return False
            if len(marks) == 1:
                if not fits_run(i, j, z, owners):
                    return False
                for s in groups[z]:
                    if (
                        i < s < j
                        and w[s] != w[j]
                        and s + j - i < 6
                        and sep[s][s + j - i] <= j - i
                    ):
                        return False
            for step in range(1, sep[i][j]):
                u, v = i + step, j + step
                if u <= j:
                    tests.append((i, j, u, v, "weight", [z] if u == j else range(5)))
                if u <= last:
                    tests.append((i, j, u, v, "large", range(5)))
                # Self-return gives a choice different from the owner.
                scope = [
                    b
                    for b in range(5)
                    if not (u <= j and sep[i][u] <= step and b == owners[i])
                ]
                tests.append((i, j, u, v, "sum", scope))
        tests.sort(key=lambda row: len(row[-1]))
        known = [[((s,), 4) for s in group] for group in groups]

        def assign(k):
            if k == len(tests):
                return True
            i, j, u, v, kind, scope = tests[k]
            for z in scope:
                if kind != "sum" and not compatible(u, v, i, groups[z]):
                    continue
                charges = [(a, m) for a, m in known[z] if separate(a, (u, v))]
                if kind == "weight":
                    if u < j and any(
                        len(a) == 1 and w[a[0]] != w[u] for a, m in charges
                    ):
                        continue
                    new = [((u, v), 7), ((u,), 4 if charges else 3)]
                elif kind == "large":
                    new = [((u, v), 8), ((u,), 3)]
                else:
                    new = [((u, v), 8)]
                if any(
                    m + r >= 11 and separate(a, b) for a, m in known[z] for b, r in new
                ):
                    continue
                known[z].extend(new)
                if assign(k + 1):
                    return True
                del known[z][-len(new) :]
            return False

        return assign(0)

    for blocks in partitions(set(range(n)), []):
        groups = blocks + [()] * (5 - len(blocks))
        owners = tuple(next(z for z in range(5) if i in groups[z]) for i in range(n))
        pairs = sorted((g[0], g[1]) for g in groups if len(g) >= 2 and g[1] < 6)
        final = max(j for i, j in pairs)
        if any(j + sep[i][j] <= final for i, j in pairs):
            continue
        choices = [
            [
                z
                for z, g in enumerate(groups)
                if z != owners[i]
                and sum(a < 6 for a in g) <= 1
                and compatible(j, 2 * j - i, i, g)
            ]
            for i, j in pairs
        ]
        for zs in product(*choices):
            marks = dict(zip(pairs, zs, strict=True))
            if fit(groups, owners, marks):
                yield owners, tuple(marks.items())


def check():
    proof = run_path(str(Path(__file__).resolve().with_name("screen.py")))
    words = set(obstructions())
    assert words == set(proof["words"](5)) and len(words) == 44
    tick = [
        comb(k + m - 1, m) * Q(k, k + m) ** k * Q(m, k + m) ** m
        for k in range(1, 6)
        for m in range(1, 7 - k)
    ]
    assert len(tick) == 15 and max(tick) == Q(5, 6) ** 6 < Q(4, 11)
    first = {(w, h, tuple(sorted(z.items()))) for w, h, z in proof["remaining"]()}
    second = {(w, h, z) for w in words - {"000001"} for h, z in collect(w)}
    assert first == second and len(second) == 42
    compressed = {(w, h[:6], z) for w, h, z in second}
    assert len(compressed) == 17 and len({(w, h) for w, h, z in compressed}) == 13
    assert len({w for w, h, z in compressed}) == 9
    print(
        "44 obstructions, 42 full assignments, 17 projected witness maps, 13 owner strings."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

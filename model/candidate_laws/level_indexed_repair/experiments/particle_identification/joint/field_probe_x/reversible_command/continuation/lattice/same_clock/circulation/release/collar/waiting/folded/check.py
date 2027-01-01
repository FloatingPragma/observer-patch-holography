"""Three folded waiting signs test reflection through a selected entrance."""

from bisect import bisect_right
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
P, Q, N = R["P"], R["Q"], R["N"]
PAIRS = tuple(product((-1, 1), repeat=2))


def next_sign(rule, a, b):
    return a if rule == "P" else rule * a * b


def instrument(rule, a, b):
    # a is the earlier mark and b is nearest the plane on the left.
    return b - a if rule == "P" else b * (1 - rule * a)


def reflected(rule, signs):
    a, b, c, d = signs
    return instrument(rule, a, b) * instrument(rule, d, c)


def check_rule(rule, groups):
    assert len(groups) == 11
    for triples in groups.values():
        assert triples == {(a, b, next_sign(rule, a, b)): 18 for a, b in PAIRS}
        assert triples == Counter({t[::-1]: v for t, v in triples.items()})
        # Every stationary extension has this successor because the same
        # three-sign table also applies one step later.
        shifted = {
            (a, b, c, next_sign(rule, b, c)): n for (a, b, c), n in triples.items()
        }
        assert sum(n * reflected(rule, x) for x, n in shifted.items()) == -2 * 72
        assert all(
            reflected(rule, (*x, last)) in (-4, 0) for x in triples for last in (-1, 1)
        )
    # All sixteen equally weighted independent four-sign words.
    assert sum(reflected(rule, x) for x in product((-1, 1), repeat=4)) == 0


def wait(t, rule, group, q, p):
    first = bisect_right(group, t)
    if rule == "P":
        hi, lo = divmod(p[t] % 36, 6)
        if first + lo >= len(group):
            return None
        base = group[first + lo]
        return next(
            (
                u
                for u in range(base, min(len(p), base + 36 * N), N)
                if p[u] % 36 == 6 * lo + hi
            ),
            None,
        )
    k, j = divmod(q[t] % 4, 2)
    target = k + 2 * ((int(rule == -1) - j - k) % 2)
    for r, u in enumerate(group[first : first + 8], 1):
        if r % 2 == j and q[u] % 4 == target:
            return u
    return None


def audit(row):
    n, _, states, p = P["read"](row)
    assert n == N == 55
    q = Q["dates"](row)[81:]
    assert len(p) == len(q)
    outside = [s[:1] + s[2:] for s in states]
    width = Counter(outside[:N])
    visits = defaultdict(list)
    for t, e in enumerate(outside):
        visits[e].append(t)
    coverage = Counter()
    for rule in ("P", 1, -1):
        groups = defaultdict(Counter)
        direct = Counter()
        for start in range(N, N + 36 * N):
            e = outside[start]
            if width[e] != 2:
                continue
            ticks = [start]
            for _ in range(4):
                u = wait(ticks[-1], rule, visits[e], q, p)
                if u is None:
                    break
                assert u > ticks[-1] and outside[u] == e
                ticks.append(u)
            signs = tuple(1 if (t - s) % N == 0 else -1 for s, t in pairwise(ticks))
            assert len(signs) >= 3
            groups[e][signs[:3]] += 1
            if len(signs) == 4:
                assert signs[3] == next_sign(rule, signs[1], signs[2])
                direct[signs] += 1
        check_rule(rule, groups)
        coverage[rule, direct.total()] += 1
        # Missing fourth signs cannot contribute a positive term.
        assert sum(n for x, n in direct.items() if reflected(rule, x) == -4) >= 373
        if direct.total() == 792:
            assert sum(n * reflected(rule, x) for x, n in direct.items()) == -1584
    return coverage


def main():
    raw = decompress((R["TALLY"] / "restart.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    totals = Counter()
    for row in json.loads(raw):
        if row["funds"] == 170000:
            totals.update(audit(row))
    assert totals.total() == 36 and totals[1, 792] == totals[-1, 792] == 12
    assert sum(k * n for (rule, k), n in totals.items() if rule == "P") == 9328
    assert min(k for _, k in totals) == 769
    print("Fourth wait coverage", totals)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

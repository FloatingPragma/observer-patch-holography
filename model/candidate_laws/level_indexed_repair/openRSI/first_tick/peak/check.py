"""Check exact first-tick witnesses and the finite calculations in the proof."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from math import comb, factorial
from pathlib import Path
from runpy import run_path


def ticks(d, g):
    """Propagate integer masses through a clock with a possible final tail."""
    r, tail = divmod(d, g)
    mass = [1] + [0] * (d - 1)
    result = []
    for n in range(1, d + 2 * g + 1):
        nxt = [0] * d
        tick = 0
        for i, value in enumerate(mass):
            end = i < d - tail and (i + 1) % g == 0
            if end:
                nxt[i + 1 - g] += value
            advance = value * (r if end else r + 1)
            if i + 1 < d:
                nxt[i + 1] += advance
            else:
                tick += advance
        assert tick + sum(nxt) == (r + 1) * sum(mass)
        result.append(Q(tick, (r + 1) ** n))
        mass = nxt
    assert all(not x for i, x in enumerate(result, 1) if i < d or (i - d) % g)
    assert result[d - 1] == Q(r, r + 1) ** r
    assert result[d + 2 * g - 1] == Q(r, r + 1) ** (r + 1) / 2
    return result[d + g - 1]


def sinks(n, edges):
    """Use total orders to generate all acyclic orientations, once each."""
    out = [0] * n
    seen = set()
    for p in permutations(range(n)):
        key = tuple(p[i] < p[j] for i, j in edges)
        if key in seen:
            continue
        seen.add(key)
        ends = set(range(n))
        for (i, j), forward in zip(edges, key, strict=True):
            ends.discard(i if forward else j)
        if len(ends) == 1:
            out[ends.pop()] += 1
    assert len(set(out)) == 1
    return out[0]


def splits():
    """Check all two-label cuts on graphs through five vertices."""
    count = 0
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [e for i, e in enumerate(pairs) if mask & (1 << i)]
            values = {}
            for s in range(1, 1 << n):
                members = [i for i in range(n) if s & (1 << i)]
                sub = [
                    (members.index(i), members.index(j))
                    for i, j in edges
                    if i in members and j in members
                ]
                values[s] = sinks(len(members), sub)
            full = (1 << n) - 1
            for i, j in pairs:
                total = sum(
                    values[s] * values[full ^ s]
                    for s in range(1, full)
                    if (s >> i) & 1 and not (s >> j) & 1
                )
                assert values[full] <= total
                count += 1
    return count


def check():
    poly = run_path(str(Path(__file__).with_name("several.py")))
    assert sum(map(len, poly["check"]())) == 56
    assert Q(3, 5) + Q(3, 10) < 1
    assert Q(2) / Q(8, 3) ** 2 < Q(8, 27)
    assert Q(8, 3) < sum(Q(1, factorial(j)) for j in range(5))
    count = 0
    for d in range(1, 41):
        for g in range(1, d + 1):
            r = d // g
            assert ticks(d, g) == Q(r, r + 1) ** (r + 1)
            count += 1
    assert count == comb(41, 2)
    assert ticks(4, 2) == Q(8, 27)
    print(count, "direct clocks,", splits(), "graph cuts, 56 polynomial coefficients")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

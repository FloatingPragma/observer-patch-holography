"""Exact finite controls for the two-state comparison at every complexity."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, prod

LENGTH = 12
EXPECTED = {
    "000001000000": Q(1, 11),
    "010110111": Q(35, 792),
    "01011100": Q(49, 2640),
    "01011101010": Q(1, 11),
    "0111001111": Q(1, 12),
    "01110100": Q(49, 2640),
    "011100101": Q(521, 35640),
}


def g(h):
    return Q(h**h, (h + 1) ** (h + 1))


def target(n):
    assert n >= 3
    return Q(8, 27) if n == 3 else g((n - 1) // 2)


def complexity(word):
    return next(i for i in range(1, len(word) + 1) if word[i:] in word[:-1])


def checks():
    assert 4 * 7 * Q(6**6, 8**8) < g(4)
    # g(1/2)^2
    assert Q(4, 27) == g(2)
    assert g(1) ** 2 * Q(4, 27) <= g(3) ** 2
    for t in range(3, 7):
        for r in range(3, 15):
            assert target(max(3, t - 1)) * target(r) < target(t + r)
    assert complexity("000001000000") == 7
    exceptional = {"000001000000"}
    for prefix in ("01011", "01110"):
        for tail in ("0" + "1" * 6, "1" + "0" * 6, "01" * 4, "10" * 4):
            if all(a != b for a, b in zip(prefix[-1] + tail, tail)):
                # The preceding bit and tail can be emitted by a two-cycle.
                continue
            word = next(
                prefix + tail[:j]
                for j in range(1, len(tail) + 1)
                if complexity(prefix + tail[:j]) == 7
            )
            exceptional.add(word)
    assert exceptional == EXPECTED.keys()


@cache
def counts(n):
    result = {}
    for a in range(n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                d = n - a - b - c
                result[a, b, c, d] = comb(n, a) * comb(n - a, b) * comb(c + d, c)
    assert sum(result.values()) == 4**n
    return result


@cache
def extensions(used):
    """Possible final list counts after a fixed ordered prefix."""
    return [
        (tuple(x + y for x, y in zip(used, extra, strict=True)), ways)
        for extra, ways in counts(LENGTH - sum(used)).items()
    ]


def paths(word):
    """Group destination paths by how many draws of each type they prescribe."""
    totals = Counter()
    for path in product((0, 1), repeat=len(word)):
        state = 0
        used = [[0] * 4 for _ in (0, 1)]
        for bit, dest in zip(word, path, strict=True):
            used[state][2 * int(bit) + dest] += 1
            state = dest
        totals[tuple(used[0]), tuple(used[1])] += 1
    return totals


def compare(word):
    """Condition each list on its final counts, starting in state 0."""
    assert len(word) <= LENGTH
    types = counts(LENGTH)
    wins = {a: dict.fromkeys(types, 0) for a in types}
    for (u, v), multiplicity in paths(word).items():
        right = extensions(v)
        for a, ways in extensions(u):
            left = ways * multiplicity
            row = wins[a]
            for b, n in right:
                row[b] += left * n
    num, den = 0, 1
    for a, row in wins.items():
        for b, value in row.items():
            total = types[a] * types[b]
            if value * den > num * total:
                num, den = value, total
    # Under independent uniform draws, each specified bit costs exactly half.
    assert sum(sum(row.values()) for row in wins.values()) == 4 ** (
        2 * LENGTH
    ) // 2 ** len(word)
    return Q(num, den)


def alternating_control(h):
    """A distinct record attaining the bound at complexity 2h+1."""
    word = "01" * h + "00"
    assert complexity(word) == 2 * h + 1
    weights = ((h + 1, 0), (1, h))
    numerator = prod(weights[i % 2][int(bit)] for i, bit in enumerate(word))
    assert Q(numerator, (h + 1) ** len(word)) == g(h)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    checks()
    for h in range(2, 51):
        alternating_control(h)
    for word, expected in EXPECTED.items():
        assert complexity(word) == 7
        bound = compare(word)
        assert bound == expected < target(7)
        print(word, bound)

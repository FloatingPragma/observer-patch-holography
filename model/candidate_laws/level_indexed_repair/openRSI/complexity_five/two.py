"""Two states and the shortest words of deterministic complexity five."""

from functools import cache
from fractions import Fraction
from itertools import product
from math import comb, prod

SIZE = 10
SPECIAL = {"00001", "010100"}


def complexity(word):
    return next(i for i in range(1, len(word) + 1) if word[i:] in word[:-1])


def obstructions():
    """Enumerate prefixes that retain complexity at most four until the last bit."""
    prefixes = ["0"]
    for _ in range(2, 18):
        keep = []
        for prefix in prefixes:
            for bit in "01":
                word = prefix + bit
                if complexity(word) <= 4:
                    keep.append(word)
                elif complexity(word[1:]) <= 4:
                    assert complexity(word) == 5
                    yield word
        prefixes = keep


@cache
def counts(n):
    """All counts for a length-n list on four symbols and their multiplicities."""
    result = {}
    for a in range(n + 1):
        for b in range(n - a + 1):
            for c in range(n - a - b + 1):
                d = n - a - b - c
                ways = comb(n, a) * comb(n - a, b) * comb(c + d, c)
                result[a, b, c, d] = ways
    assert sum(result.values()) == 4**n
    return result


@cache
def extensions(used):
    """If given an ordered prefix, count its possible completions by final type."""
    result = []
    for rest, ways in counts(SIZE - sum(used)).items():
        full = tuple(x + y for x, y in zip(used, rest, strict=True))
        result.append((full, ways))
    return result


def compare(word):
    """Fix state 0 as the start. Count both lists through every possible path."""
    assert len(word) <= SIZE
    types = counts(SIZE)
    wins = {a: dict.fromkeys(types, 0) for a in types}
    for path in product((0, 1), repeat=len(word)):
        state = 0
        used = [[0] * 4 for _ in (0, 1)]
        for bit, dest in zip(word, path, strict=True):
            used[state][2 * int(bit) + dest] += 1
            state = dest
        right = extensions(tuple(used[1]))
        for a, na in extensions(tuple(used[0])):
            row = wins[a]
            for b, nb in right:
                row[b] += na * nb
    best_num, best_den = 0, 1
    for a, row in wins.items():
        for b, num in row.items():
            den = types[a] * types[b]
            assert 27 * num < 4 * den, (word, a, b)
            if num * best_den > den * best_num:
                best_num, best_den = num, den
    # Over all lists, every specified label sequence has the same count.
    assert sum(sum(row.values()) for row in wins.values()) == 4 ** (
        2 * SIZE
    ) // 2 ** len(word)
    return Fraction(best_num, best_den)


def two_cycle(word, start=0, zero_weight=2):
    """State 0 emits 0 with probability zero_weight/3. State 1 emits 0 for sure."""
    state = start
    factors = []
    for bit in word:
        factors.append([[zero_weight, 3 - zero_weight], [3, 0]][state][int(bit)])
        state = 1 - state
    return Fraction(prod(factors), 3 ** len(word))


def check():
    words = list(obstructions())
    assert len(set(words)) == len(words) == 16
    assert SPECIAL.issubset(words)
    assert two_cycle("00001") == Fraction(4, 27)
    assert two_cycle("010100", 1, 1) == Fraction(4, 27)
    assert Fraction(4 * 2**2 * 3**3, 5**5) < Fraction(4, 27)
    bounds = {word: compare(word) for word in words if word not in SPECIAL}
    assert len(bounds) == 14 and max(bounds.values()) == Fraction(7, 50)
    return bounds


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for word, bound in check().items():
        print(word, bound)

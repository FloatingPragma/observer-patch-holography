"""Full-length exchange witnesses. Standard library, Python 3.11 or later."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations
from math import factorial


def bound(n, s):
    """Uniform guarantee at this n and exact overlap s."""
    assert n >= 3 and 0 < s < 1
    s = Q(s)
    return s ** (2 * n + 4) * (1 - s) ** (n + 4) / (512 * factorial(n) ** 4)


def distance(g, h):
    return sum(x != y for x, y in zip(g, h, strict=True))


def exceptional(g):
    return g == tuple(range(len(g))) or all(
        i != j and g[j] == i for i, j in enumerate(g)
    )


def exchange(g, word, i, j):
    h, other = list(g), list(word)
    for p in (i, j):
        h[p], other[p] = other[p], h[p]
    return tuple(h), tuple(other)


def kind(word):
    """Classify the overlap with the identity column by the rare position."""
    (x, many), (y, one) = Counter(word).most_common()
    assert many == len(word) - 1 and one == 1
    j = word.index(y)
    return "A" if j == x else "B" if j == y else "C"


def witness(g):
    """Choose one pair and both tests. Positions and labels start at zero."""
    assert not exceptional(g)
    places = range(len(g))
    i = next((a for a in places if g[a] == a), None)
    if i is None:
        i = next(a for a in places if g[g[a]] != a)
        j, expected = g[i], "CABC"
    else:
        j = next(a for a in places if g[a] != a)
        expected = "ACCB"

    # Conjugate the permutation and relabel the test words, taking i,j to 0,1.
    order = (i, j) + tuple(a for a in places if a not in (i, j))
    position = {old: new for new, old in enumerate(order)}

    def move(w):
        return tuple(position[w[a]] for a in order)

    identity = tuple(places)
    assert move(identity) == identity
    x, y = g[i], g[j]
    h = list(g)
    h[i], h[j] = y, x
    h = tuple(h)
    observed = ""
    for rare_at, rare, common in ((i, y, x), (j, x, y)):
        word = tuple(rare if a == rare_at else common for a in places)
        swapped, other = exchange(g, word, i, j)
        assert swapped == h and tuple(sorted(h)) == identity
        assert exchange(move(g), move(word), 0, 1) == (move(h), move(other))
        assert distance(g, word) == distance(move(g), move(word))
        pair = kind(word) + kind(other)
        assert pair == kind(move(word)) + kind(move(other))
        observed += pair
    assert observed == expected
    return observed


def check_size(n):
    """Check every permutation and the exact row polynomials, without building G."""
    assert n >= 3
    labels = tuple(range(n))
    transposition = (1, 0) + labels[2:]
    counts = Counter()
    # At row identity, count s^d by the value g(j). Every other row is an
    # alphabet permutation of this one. Compare coefficients before choosing s.
    rows = [[[0] * (n + 1) for _ in labels] for _ in labels]
    for g in permutations(labels):
        d = distance(labels, g)
        for j, letter in enumerate(g):
            rows[j][letter][d] += 1
        if exceptional(g):
            assert not exceptional(tuple(transposition[y] for y in g))
            counts["exceptional"] += 1
        else:
            counts[witness(g)] += 1

    diag, off = rows[0][:2]
    for j in labels:
        for letter in labels:
            assert rows[j][letter] == (diag if letter == j else off)
    assert off[2] == 1 and sum(off) == sum(diag) == factorial(n - 1)
    assert sum(counts.values()) == factorial(n)
    assert set(counts) == {"exceptional", "ACCB", "CABC"}
    return tuple(counts[key] for key in ("exceptional", "ACCB", "CABC"))


# Pairs represent r + t sqrt(7) using rational arithmetic.
def multiply(x, y):
    r, t = x
    v, w = y
    return r * v + 7 * t * w, r * w + t * v


def numeric():
    """Certify one fixed exchange at n=3, s=1/2 by spectral projectors."""
    labels = tuple(permutations(range(3)))
    f = labels[0]
    signs = [
        (-1) ** sum(g[i] > g[j] for j in range(3) for i in range(j)) for g in labels
    ]
    ones = [[Q(1, 6)] * 6 for _ in labels]
    parity = [[Q(i * j, 6) for i in signs] for j in signs]
    rest = [
        [int(i == j) - ones[i][j] - parity[i][j] for j in range(6)] for i in range(6)
    ]
    projectors = (ones, parity, rest)
    eigenvalues = (Q(2), Q(1, 2), Q(7, 8))
    for p in projectors:
        for q in projectors:
            for i in range(6):
                for j in range(6):
                    assert sum(p[i][a] * q[a][j] for a in range(6)) == (
                        p[i][j] if p is q else 0
                    )
    for i, g in enumerate(labels):
        for j, h in enumerate(labels):
            gram = sum(
                lam * p[i][j] for lam, p in zip(eigenvalues, projectors, strict=True)
            )
            assert gram == Q(1, 2 ** distance(g, h))

    def overlap(word):
        # X_word / sqrt(2) = (G^(-1/2) v)_f / sqrt(2).
        v = [Q(1, 2 ** distance(g, word)) for g in labels]
        u, w, z = [sum(a * b for a, b in zip(p[0], v, strict=True)) for p in projectors]
        return u / 2 + w, 2 * z / 7

    word = (1, 0, 0)
    h, other = exchange(f, word, 0, 1)
    assert h == (1, 0, 2) and other == (0, 1, 0)
    assert kind(word) + kind(other) == "AB"
    aa = overlap(f)
    assert aa == (Q(1, 4), Q(1, 6))
    left = multiply(aa, overlap(word))
    right = multiply(overlap(h), overlap(other))
    delta = tuple(2 * (y - x) for x, y in zip(left, right, strict=True))
    assert delta == (Q(1, 16), -Q(5, 336))
    # lambda_min(Y) = 1/sqrt(2), so a lambda_min(Y) equals aa.
    value = tuple(c / 8 for c in multiply(aa, multiply(delta, delta)))
    assert value == (-Q(78, 774144), Q(43, 774144))
    lower = Q(26457, 10000)
    assert lower**2 < 7
    assert value[0] + lower * value[1] > Q(46, 10**6) > bound(3, Q(1, 2))
    return value


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n in range(3, 9):
        print(n, "exceptional, ACCB, CABC", check_size(n))
    print("n=3, s=1/2, certified gap in 1 and sqrt(7)", numeric())

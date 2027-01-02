"""Exact checks for the first-tick bound and the two cycle obstructions."""

from fractions import Fraction as F
from itertools import product
from math import comb


def cap(k):
    return F(k, k + 1) ** (k + 1)


def mass(k, m):
    return comb(k + m - 1, m) * F(k**k * m**m, (k + m) ** (k + m))


def complexity(w):
    return next(i for i in range(1, len(w) + 1) if w[i:] in w[:-1])


def incompatible(u, v):
    return not (u.startswith(v) or v.startswith(u))


def cases(d, y):
    """Compare the two obstructions with all d possible return positions."""
    w = "0" * (d - 1) + "1" + y
    broken = all(not (("0" * j + "1") * len(y)).startswith(y) for j in range(d))
    assert broken == (complexity(w) > d)
    if y.startswith("0" * d):
        kind = 1
    else:
        r = y.find("1")
        kind = 2 if r >= 0 and incompatible(y, y[r + 1 :]) else 0
    assert bool(kind) == broken
    return kind


def controls():
    """The same first tick allows certainty until the continuation fails."""
    counts = [0, 0, 0]
    for d in range(2, 9):
        prefix = "0" * (d - 1) + "1"
        for size in range(11):
            for tail in product("01", repeat=size):
                counts[cases(d, "".join(tail))] += 1
        assert complexity(prefix * 3) == d
        assert complexity(prefix + "10") == complexity(prefix + "0" * d) == d + 1
        # The d-state ladder ticks at d+1 exactly when it waits once.
        advance = F(d, d + 1)
        assert d * (1 - advance) * advance**d == cap(d)
        assert max(cap(d - 1), F(8, 27)) <= cap(d)
        for k in range(1, d):
            for m in range(1, d - k + 1):
                ratio = F(m + 1, m) ** m * F(k + m, k + m + 1) ** (k + m + 1)
                assert mass(k, m + 1) / mass(k, m) == ratio < 1
                assert mass(k, m) <= mass(k, 1) == cap(k) <= cap(d - 1)
    assert counts == [301, 1009, 13019]
    word = "00000110"
    a, b = "01", "1"
    encoded = "".join(a if bit == "0" else b for bit in word)
    assert incompatible(a, b) and encoded == "01010101011101"
    assert complexity(encoded) == 11
    # With compatible blocks 0,00 the same test becomes all zeros.
    assert not incompatible("0", "00")
    assert complexity(word.replace("1", "00")) == 1
    return counts


def kernel(d):
    """A positive rule with correlated emission and destination."""
    weights = [
        [1 + (3 * i * j + 2 * j + i) % 7 for j in range(2 * d)] for i in range(d)
    ]
    return [
        [[F(x, sum(row)) for x in row[h * d : (h + 1) * d]] for row in weights]
        for h in range(2)
    ]


def act(matrix, column):
    return [sum(x * y for x, y in zip(row, column, strict=True)) for row in matrix]


def model(d):
    """Check the terminal estimates for each possible last state."""
    states = range(d)
    zero, one = kernel(d)
    ones = [F(1)] * d
    a = act(one, ones)
    assert all(0 < p < 1 for p in a)
    c = cap(d - 1)

    def run(word, final=ones):
        v = final
        for letter in reversed(word):
            v = act(zero if letter == "0" else one, v)
        return v

    prefix = "0" * (d - 1) + "1"
    h = max(run("0" * d))
    assert max(run(prefix + "0" * d)) <= h * max(c, 1 - h)

    for r in range(d):
        block = "1" + "0" * r
        alpha = [run(block, [F(i == j) for i in states])[j] for j in states]
        for ell in range(4):
            # Test both first symbols of L, including r=0 and ell=0.
            for last in ("0", "11"):
                v = block * ell + last
                if not v.startswith("1") or not incompatible(last, block):
                    continue
                y = "0" * r + v
                assert cases(d, y) == 2
                q = run(v)
                b = run("1" + y)
                assert b == run(block, q)
                for t in states:
                    m = max(q[s] for s in states if s != t)
                    g = b[t] / a[t]
                    assert q[t] + b[t] <= a[t]
                    assert q[t] <= a[t] * (1 - alpha[t])
                    assert g <= m + alpha[t] * (1 - alpha[t] - m)
                    assert g <= (1 + m) ** 2 / 4
                    assert (1 - m) * g <= F(8, 27)
                    # All zero-path orders ending at t give the same upper bound.
                    for prev in product(states, repeat=d - 1):
                        if len(set((*prev, t))) < d:
                            continue
                        value = b[t] + (1 - a[t]) * c
                        for s in reversed(prev):
                            value = c * b[s] + (1 - a[s]) * value
                        assert value <= max(c, (1 - m) * g)
                assert max(run(prefix + y)) <= max(c, F(8, 27))


def check():
    counts = controls()
    for d in (2, 3, 4):
        model(d)
    return counts, cap(5)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(check())

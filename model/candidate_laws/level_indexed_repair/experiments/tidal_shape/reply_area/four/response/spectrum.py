"""Exact frequency support of every scalar function of one last door."""

from collections import Counter


def cyclotomic(order):
    if order in (5, 11):
        return [1] * order
    assert order == 55
    # (1 + x^11 + ... + x^44) / (1 + x + ... + x^4)
    poly = [int(i % 11 == 0) for i in range(45)]
    quotient = []
    for i in range(41):
        quotient.append(poly[i])
        for j in range(5):
            poly[i + j] -= quotient[-1]
    assert not any(poly)
    return quotient


def independent(word, order):
    """The two indicator coefficients are independent over the reals."""
    h = [0] * order
    for i, x in enumerate(word):
        if x == 0:
            for j, y in enumerate(word):
                if y == 1:
                    h[(i - j) % order] += 1
                    h[(j - i) % order] -= 1
    f = cyclotomic(order)
    for i in reversed(range(order - len(f) + 1)):
        lead = h[i + len(f) - 1]
        for j, c in enumerate(f):
            h[i + j] -= lead * c
    return any(h)


def check(states, path):
    assert len(states) == 55
    for i, word in enumerate(zip(*states)):
        # No shorter cyclic period can explain this one reader's report.
        assert len({word[k:] + word[:k] for k in range(55)}) == 55
        assert independent(word, 55) and independent(word, 11)
        ends = i in (path[0], path[-1])
        assert independent(word, 5) == ends
        sums = [Counter(word[j::5]) for j in range(5)]
        # The uncentred numerical label has all 55 bins. At a middle
        # reader one indicator misses order five, giving a sharp bound.
        assert len({s[1] + 2 * s[2] for s in sums}) > 1
        flat = [len({s[d] for s in sums}) == 1 for d in range(3)]
        assert sum(flat) == (0 if ends else 1)

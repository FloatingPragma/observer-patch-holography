"""Exact controls for weighted peaks, entrance cutoffs and three-run complexity."""

from fractions import Fraction as Q
from itertools import product


def weighted_clock(d, g, theta):
    """Emit the first 1 on the final advance, repeating whole g-state blocks."""
    r = d // g
    repeat = (1 - theta) / (r + 1)
    mass = [Q(1)] + [Q(0)] * (d - 1)
    for use in range(1, d + g + 1):
        nxt = [Q(0)] * d
        for i, weight in enumerate(mass):
            if i < r * g and (i + 1) % g == 0:
                nxt[i + 1 - g] += weight * repeat
                weight *= 1 - repeat
            if i + 1 < d:
                nxt[i + 1] += weight
            else:
                tick = weight
        assert tick + sum(nxt) == sum(mass)
        if use == d:
            early = tick
        elif use == d + g:
            assert early == (1 - repeat) ** r
            assert tick == early * r * repeat
            assert tick + theta * early == ((r + theta) / (r + 1)) ** (r + 1)
        else:
            assert tick == 0
        mass = nxt


def check():
    for d in range(1, 13):
        for g in range(1, d + 1):
            for a in range(5):
                weighted_clock(d, g, Q(a, 4))

    for r, m in product(range(1, 25), range(1, 101)):
        x = m - 1 - m // (r + 2)
        assert 0 <= x < m
        assert x < (r + 1) * (m - x)
        assert x + 1 >= (r + 1) * (m - x - 1)

    for m, n, tail in product(range(1, 13), repeat=3):
        word = "0" * m + "1" * n + "0" * tail
        size = next(j for j in range(1, len(word) + 1) if word[j:] in word[:-1])
        assert size == m + n + (tail > m)
        for d in range(1, size - 1):
            g = size - d
            r = max(1, max(m + 1 - g, n + (tail > m) - g) // g)
            assert r <= max(1, d // g)
            if m <= d:
                assert d - m == n + (tail > m) - g < n
                if tail <= m:
                    assert d - m < (r + 1) * (n - (d - m))
            if n - 1 + (tail > m) <= d:
                assert d - (n - 1 + (tail > m)) == m + 1 - g < m
    print("390 weighted clocks, 2400 entrance cutoffs, 1728 three-run words")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check()

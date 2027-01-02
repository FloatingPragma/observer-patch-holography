"""Exact minorant for two distinct zero times with relative difference up to 5/12."""

from fractions import Fraction as Q
from math import factorial

S = 10**6
D = 200**132 * factorial(133)


def trig(n):
    # Maclaurin series through degree 132 at x=n/200.
    c = s = sinc = 0
    term = D
    for k in range(133):
        if k % 2:
            s += term
        else:
            c += term
            sinc += term // (k + 1)
        # Sign is unchanged going from an even to an odd power.
        term = term * (n if k % 2 == 0 else -n) // (200 * (k + 1))
    return c * S // D, s * S // D, sinc * S // D


def check():
    assert 30**133 * S < factorial(133)
    circles = [trig(5*j) for j in range(501)]
    minimum = 100 * 6000 * S**2
    for i in range(501):
        n = 12 * i
        c, s, _ = trig(n)
        for j in range(i + 1):
            b, _, r = circles[j]
            value = (30 * n - 16000) * S**2 + (16500 * c + 9000 * s) * b - 24 * n * c * r
            minimum = min(minimum, value)
    print("Scaled minimum", minimum, "out of", 6000 * S**2)
    assert minimum * 25 > 6000 * S**2
    # Interpolation error less than .02 plus rounding error below .001.
    assert 100 * (29 * 144 + 2 * 16 * 60 + 12 * 25) < 2 * 8 * 200**2
    assert 29 * 5 * 1000 < S
    assert Q(1, 25) > Q(21, 1000)
    assert 30 * Q(1, 5) > Q(8, 3) + Q(16, 5)
    # Larger relative difference, single gap. Then three or four gaps.
    lo = Q(25, 8)  # pi > lo
    assert lo / (1-Q(5, 12)) > Q(16, 3)
    assert Q(32, 3) > Q(16, 3) + 4 * Q(22, 7) / 3
    assert Q(16, 3) + 4 * lo / 3 == Q(19, 2)
    word = "20102"
    assert word[0] != word[2] != word[4]
    assert all(a != b for a, b in zip(word, word[1:]))
    assert all(any(a != b for a, b in zip(word, word[k:])) for k in (1, 2, 3))
    assert 3 * Q(22, 7) < Q(19, 2)
    print("Certain readings", word, "force equal gaps for m <= 19/2")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

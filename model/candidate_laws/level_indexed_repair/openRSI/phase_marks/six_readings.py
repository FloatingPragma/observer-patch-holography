"""Sharp costs for four to six distinct readings. Run python3 -IBS six_readings.py."""

from fractions import Fraction as Q
from itertools import groupby, product
from math import factorial

PI_LOW, PI_HIGH = Q(314, 100), Q(22, 7)
DEGREE = 128
DEN = 40**DEGREE * factorial(DEGREE)
COEFF = tuple(
    (-1) ** (k // 2) * (DEN // (40**k * factorial(k))) for k in range(DEGREE + 1)
)


def trig(n):
    """Cosine and sine polynomials at n/40, each multiplied by DEN."""
    square = n * n
    cosine = COEFF[-1]
    sine = 0
    for k in range(DEGREE - 2, -1, -2):
        cosine = cosine * square + COEFF[k]
        sine = sine * square + COEFF[k + 1]
    return cosine, sine * n


def middle_gap():
    # The sector at and beyond x=6.
    assert 117**2 + 134**2 < 180**2
    assert 61**2 + 17**2 < 65**2
    assert 600 - 180 - 65 - (26 + 15 + 12) > 228

    # At (x,y)=(i/10,j/40), use exact integer arithmetic in units 1/(100 DEN).
    largest = 20 * 60 + 60
    assert Q(largest, 40) < 32
    cosine, sine = zip(*(trig(n) for n in range(largest + 1)))
    vertices = []
    for i in range(61):
        base = (
            10 * i * DEN
            + 117 * cosine[4 * i]
            + 134 * sine[4 * i]
            + 61 * cosine[8 * i]
            + 17 * sine[8 * i]
        )
        for j in range(-i, i + 1):
            value = (
                base
                + 26 * cosine[12 * i + j]
                + 15 * cosine[16 * i + j]
                + 12 * cosine[20 * i + j]
            )
            vertices.append((value, i, j))
    assert len(vertices) == 3721
    least, i, j = min(vertices)
    assert (i, j) == (36, -36)
    minimum = Q(23005, 10000)
    assert least > 100 * DEN * minimum
    remainder = Q(32 ** (DEGREE + 1), factorial(DEGREE + 1))
    assert remainder < Q(1, 10**15)
    assert 117 + 134 + 61 + 17 + 26 + 15 + 12 == 382 < 400

    # Absolute sums of the twice differentiated coefficients in hundredths.
    assert 117 + 134 + 4 * (61 + 17) + 9 * 26 + 16 * 15 + 25 * 12 == 1337
    assert 3 * 26 + 4 * 15 + 5 * 12 == 198
    assert 26 + 15 + 12 == 53
    dx, dy = Q(1, 10), Q(1, 40)
    interpolation = (14 * dx**2 + 2 * 2 * dx * dy + dy**2) / 8
    assert interpolation < Q(19, 1000)
    assert minimum - 4 * remainder - interpolation > Q(228, 100)

    # Under the proposed upper cost, 4l+h <= 25 pi/6, measured in hbar/E.
    low = Q(2, 3)  # lower bound on l/pi from two consecutive shortest gaps
    high = (Q(25, 6) - 2) / 3  # strict upper bound since l+h > 2 pi
    assert 2 / high - 1 == Q(23, 13) > Q(7, 4)
    assert Q(25, 6) / low - 4 == Q(9, 4)
    assert high * PI_HIGH < Q(228, 100)
    print("Middle gap: 3,721 vertices, minimum at (36,-36), lower bound 2.28.")


def other_patterns():
    """Check the multiplicity and run arguments for every shortest-gap placement."""
    for n in (4, 5, 6):
        gaps = n - 1
        target = Q(gaps**2, n)
        # The Fourier construction in pi*hbar units, with T=1.
        assert sum(Q(2 * j * gaps, n) for j in range(n)) / n == target
        assert all(k % n for k in range(1, n))
        for shortest in product((False, True), repeat=gaps):
            j = sum(shortest)
            if j in (0, gaps):
                continue
            assert any(x != y for x, y in zip(shortest, shortest[1:]))
            run = max(len(list(r)) for bit, r in groupby(shortest) if bit)
            if n == 4:
                lower = Q(5, 2) * PI_LOW
            elif j <= 2:
                lower = Q(32, 3) if n == 5 else Q(40, 3)
            elif n == 5:
                assert j == 3 and run >= 2
                lower = Q(10, 3) * PI_LOW
            elif j == 3:
                lower = Q(5, 2) * PI_LOW + Q(16, 3)
            elif shortest[2]:
                assert j == 4 and run >= 3
                lower = Q(17, 4) * PI_LOW
            else:
                assert shortest == (True, True, False, True, True)
                continue  # Handled by middle_gap().
            assert lower > target * PI_HIGH
        print(n, "readings, minimum in pi*hbar units", target)


def check():
    middle_gap()
    other_patterns()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

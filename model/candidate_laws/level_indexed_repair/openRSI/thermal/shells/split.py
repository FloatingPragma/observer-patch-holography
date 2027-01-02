"""Check the four-reading bound in SPLIT.md. Run python3 -IBS split.py."""

from fractions import Fraction as Q
from math import factorial

DEGREE = 96
DEN = 16**DEGREE * factorial(DEGREE)
COEFF = tuple(
    (-1) ** (k // 2) * (DEN // (16**k * factorial(k))) for k in range(DEGREE + 1)
)


def trig(n):
    """Cosine and sine at n/16 through degree 96, scaled by DEN."""
    square = n * n
    cosine = COEFF[-1]
    sine = 0
    for k in range(DEGREE - 2, -1, -2):
        cosine = cosine * square + COEFF[k]
        sine = sine * square + COEFF[k + 1]
    return cosine, sine * n


def check():
    # l/pi >= 1/2, (l+h)/pi > 2 and (2l+h)/pi <= 18/7.
    limit = Q(18, 7)
    upper = limit - 2
    assert upper == Q(4, 7)
    assert 2 / upper - 1 == Q(5, 2)
    assert limit / Q(1, 2) - 2 == Q(22, 7) < Q(7, 2)
    target = Q(18, 10)
    assert upper * Q(22, 7) < target

    # Tail x >= 4. Coefficients in hundredths.
    assert 130**2 + 100**2 < 165**2
    assert 400 - 165 - 22 - 26 - 5 > 100 * target

    # Exact Taylor numerators at x=i/8, y=j/16.
    last = (10 + 1) * 32
    assert Q(last, 16) == 22
    cosine, sine = zip(*(trig(k) for k in range(last + 1)))
    vertices = []
    for i in range(33):
        base = 100 * i * (DEN // 8) + 130 * cosine[2 * i] + 100 * sine[2 * i]
        for j in range(-i, i + 1):
            value = (
                base
                + 22 * cosine[6 * i + j]
                + 26 * cosine[8 * i + j]
                + 5 * cosine[10 * i + j]
            )
            vertices.append((value, i, j))
    assert len(vertices) == 1089
    least, i, j = min(vertices)
    assert (i, j) == (24, -11)
    floor = Q(1829, 1000)
    assert least > floor * 100 * DEN
    remainder = Q(22 ** (DEGREE + 1), factorial(DEGREE + 1))
    assert remainder < Q(1, 10**15)
    assert 130 + 100 + 22 + 26 + 5 == 283 < 300

    # Absolute coefficient sums after two derivatives, in hundredths.
    assert 130 + 100 + 9 * 22 + 16 * 26 + 25 * 5 == 969 < 1000
    assert 3 * 22 + 4 * 26 + 5 * 5 == 195 < 200
    assert 22 + 26 + 5 == 53 < 100
    dx, dy = Q(1, 8), Q(1, 16)
    interpolation = (10 * dx**2 + 2 * 2 * dx * dy + dy**2) / 8
    assert interpolation == Q(49, 2048) < Q(24, 1000)
    assert floor - 3 * remainder - interpolation > target

    # All other unequal patterns. Compare ratios to pi, using pi < 22/7.
    assert min(Q(8, 3), 2 + Q(8, 3) / Q(22, 7), 3) > limit
    print("1,089 vertices, minimum at (24,-11). D > 1.8 and ET/hbar > 18*pi/7.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

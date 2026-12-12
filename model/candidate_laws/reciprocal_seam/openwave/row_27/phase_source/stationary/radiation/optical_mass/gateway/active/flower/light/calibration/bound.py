"""Rational upper bound on the shaped visibility from finite triangular walks."""

from fractions import Fraction as Q

FLOWER = {
    (0, 0): 2,
    (1, 0): 1,
    (-1, 0): 1,
    (0, 1): 1,
    (0, -1): 1,
    (1, -1): 1,
    (-1, 1): 1,
}


def step(data):
    """One application of 9I-H."""
    out = {}
    for (i, j), a in data.items():
        for (x, y), b in FLOWER.items():
            pos = (i + x, j + y)
            out[pos] = out.get(pos, 0) + a * (b + int(x == y == 0))
    return out


def spectral_lower(degree=32):
    m = []
    current = FLOWER
    for i in range(degree + 3):
        m.append(Q(sum(w * current[k] for k, w in FLOWER.items()), 9**i))
        if i < degree + 2:
            current = step(current)
    assert m[0] == 10 and 9 * (m[0] - m[1]) == 24

    def term(i):
        return 3 * (
            m[i] + (m[i] - m[i + 1]) / 8 + 3 * (m[i] - 2 * m[i + 1] + m[i + 2]) / 128
        )

    tail = Q(1)
    total = term(0)
    for i in range(1, degree):
        c = tail / (2 * i)
        tail -= c
        total -= c * term(i)
    return total - tail * term(degree)


def certificate():
    low = spectral_lower()
    assert low > Q(1475, 100)
    t = Q(1)
    upper = t
    for i in range(1, 7):
        t *= -low / (72 * i)
        upper += t
    v = Q(815, 1000)
    assert 0 < low / 72 < 1 and upper < v
    assert (16 + Q(4, 64)) * v**48 < Q(9, 10000)
    assert Q(3, 2) ** 4 * v**32 < 1
    h = Q(1, 3)
    assert (
        Q(15, 1000) < 18 * (h - h**3 / 6) / (128 * 3) < 18 * h / (128 * 3) == Q(1, 64)
    )
    assert 32 * Q(9, 10000) < 2 * Q(15, 1000) < 1 - Q(32, 64)
    return dict(
        spectral=[low.numerator, low.denominator],
        visibility_upper=float(v),
        ticket_bound=32,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(certificate())

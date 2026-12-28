"""Exact spherical controls and finite-resolution bounds for a transverse area survey."""

from fractions import Fraction as F
from math import comb


def add(a, b):
    return [
        x + y
        for x, y in zip(
            a + [0] * max(0, len(b) - len(a)),
            b + [0] * max(0, len(a) - len(b)),
            strict=True,
        )
    ]


def scale(a, x):
    return [n * x for n in a]


def mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def derivative(a):
    return [i * n for i, n in enumerate(a) if i]


def at(a, x):
    return sum(n * x**i for i, n in enumerate(a))


def positive(a, upper):
    """Strict Bernstein positivity on [0, upper], using eight subintervals."""
    n = len(a) - 1
    width = upper / 8
    for step in range(8):
        left = step * width
        local = [
            sum(a[k] * comb(k, j) * left ** (k - j) * width**j for k in range(j, n + 1))
            for j in range(n + 1)
        ]
        beta = [
            sum(local[j] * F(comb(k, j), comb(n, j)) for j in range(k + 1))
            for k in range(n + 1)
        ]
        assert min(beta) > 0


def profile(sign, h):
    # Normalize A by 4π and V by 4π. u(y) = f(sqrt(y))²/y.
    a = F(sign, 128)
    u = add([1, F(-1, 4)], scale([0, 5, -35, 36], a / 6))
    du, ddu = derivative(u), derivative(derivative(u))
    y = [0, 1]
    upper = (1 + h) ** 2
    positive(u, upper)
    positive(add(u, mul(y, du)), upper)  # f' positive
    negative = add(
        mul(y, mul(du, du)), scale(mul(u, add(scale(du, 3), scale(mul(y, ddu), 2))), -1)
    )
    positive(negative, upper)  # -f''/r is positive, including the limit at zero

    def volume(r):
        return sum(v * r ** (3 + 2 * j) / (3 + 2 * j) for j, v in enumerate(u))

    def area(r):
        return r * r * at(u, r * r)

    assert volume(F(1, 2)) == F(77, 1920) and volume(F(1)) == F(17, 60)
    assert area(F(1)) == F(3, 4) + a
    lower = (volume(F(1)) - volume(1 - h)) / h
    upper = (volume(1 + h) - volume(F(1))) / h
    assert lower < area(F(1)) < upper
    return lower, upper


def main():
    h = F(1, 256)
    low, high = profile(-1, h), profile(1, h)
    assert low[1] < high[0]
    # Per-volume absolute error in units of 4π, independently bounded at all three radii.
    error = F(1, 2**18)
    margin = 2 * error / h
    assert low[1] + margin < high[0] - margin
    for name, (a, b) in (("low", low), ("high", high)):
        print(
            name,
            "normalized area interval including volume error",
            float(a - margin),
            float(b + margin),
        )
    lo = 2 * (high[0] - low[1]) - 4 * margin
    hi = 2 * (high[1] - low[0]) + 4 * margin
    assert lo > 0 and lo <= F(1, 32) <= hi
    print("normalized positive four-area contrast within", float(lo), float(hi))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main()

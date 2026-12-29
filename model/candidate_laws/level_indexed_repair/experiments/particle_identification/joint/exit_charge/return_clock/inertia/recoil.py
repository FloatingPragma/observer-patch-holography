"""Exact examples and a conservative resolution check for two-body stopping work."""

from fractions import Fraction as F


def solve(first, second):
    x, y = first
    z, w = second
    d1, d2 = (y * y - x * x) / 2, (w * w - z * z) / 2
    det = z * y - x * w
    if det == 0:
        raise ValueError("The paired equations do not have rank two.")
    a, b = (y * d2 - w * d1) / det, (x * d2 - z * d1) / det
    assert a > 0 and b > 0
    for u, v in (first, second):
        assert u * (u + 2 * a) == v * (v + 2 * b)
    return a, b


def interval_ratio(first, second, error):
    """Four independent absolute work intervals, for the positive example below."""

    def measured(value):
        return (value - error, value + error)

    def product(a, b):
        assert min(*a, *b) > 0
        return a[0] * b[0], a[1] * b[1]

    def difference(a, b):
        return a[0] - b[1], a[1] - b[0]

    def rhs(x, y):
        lo, hi = difference(product(y, y), product(x, x))
        return lo / 2, hi / 2

    x, y, z, w = map(measured, (*first, *second))
    d1, d2 = rhs(x, y), rhs(z, w)
    det = difference(product(z, y), product(x, w))
    num = difference(product(y, d2), product(w, d1))
    den = difference(product(x, d2), product(z, d1))
    assert min(*det, *num, *den) > 0
    return num[0] / den[1], num[1] / den[0]


def check():
    first = (F(5, 4), F(7, 4))
    second = (F(8, 3), F(10, 3))
    assert solve(first, second) == (2, 1)
    for k in (F(1, 10), F(7)):
        assert solve(tuple(k * x for x in first), tuple(k * x for x in second)) == (
            2 * k,
            k,
        )
    for a, b in ((F(2), F(1)), (F(17, 5), F(2))):
        x, y = first
        assert x * (x + 2 * a) == y * (y + 2 * b)
    lo, hi = interval_ratio(first, second, F(1, 10000))
    assert F(19, 10) < lo <= 2 <= hi < F(21, 10)
    print(
        "Two stopped-work pairs recover mass ratio 2; at ±0.0001 per reading, certified interval:",
        float(lo),
        float(hi),
    )


if __name__ == "__main__":
    check()

"""Certify the diagonal bound for the calibrated binary channels in README.md."""

from fractions import Fraction as F
from functools import cache
from math import isqrt

SCALE = 2**60
TERMS = 19


@cache
def unit_log(x):
    """Floor each term in twice the atanh series. Return outward dyadics."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    a, b = z.numerator, z.denominator
    steps = range(1, 2 * TERMS, 2)
    total = sum((2 * SCALE * a**j) // (j * b**j) for j in steps)
    return F(total, SCALE), F(total + TERMS + 1, SCALE)


LOG2 = unit_log(F(2))


def log(x):
    """Enclose ln x for rational x >= 1."""
    assert x >= 1 and isinstance(x, F)
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if 2**k > x:
        k -= 1
    lo, hi = unit_log(x / (2**k))
    return k * LOG2[0] + lo, k * LOG2[1] + hi


@cache
def h(p):
    assert 0 <= p <= F(1, 2)
    if not p:
        return F(0), F(0)
    a, b = log(1 / p), log(1 / (1 - p))
    return tuple(p * a[i] + (1 - p) * b[i] for i in (0, 1))


LOG3 = log(F(3))
T = tuple((5 * LOG2[i] - 3 * LOG3[1 - i]) / 2 for i in (0, 1))


def root(x):
    assert 0 < x < 1
    v = isqrt((x.numerator * SCALE**2) // x.denominator)
    return F(v, SCALE), F(v + 1, SCALE)


def f(d):
    lo, hi = root(1 - d)
    return h((1 - hi) / 2)[0], h((1 - lo) / 2)[1]


def A(d):
    lo, hi = root(1 - d)
    return (
        log((1 + lo) / (1 - lo))[0] / (2 * hi),
        log((1 + hi) / (1 - hi))[1] / (2 * lo),
    )


@cache
def inverse(low, high):
    """Enclose f inverse by bracketing p in h(p) then using d=4p(1-p)."""
    assert 0 < low <= high < LOG2[0]
    a, b = F(0), F(1, 2)
    for _ in range(34):
        p = (a + b) / 2
        left, right = h(p)
        if right < low:
            a = p
        elif left > high:
            b = p
        else:
            break
    return 4 * a * (1 - a), 4 * b * (1 - b)


def bounds():
    j = 2 * TERMS + 1
    assert F(2, 3**j * j) / (1 - F(1, 9)) < F(1, SCALE)
    t, upper = T
    assert F(".08494") < t <= upper < F(".08495") and 4 * upper < LOG2[0]
    dl, du = inverse(*T)
    assert F("3.5108") * upper**2 < 2 * t - h(du / 2)[1]
    assert 2 * upper - h(dl / 2)[0] < F("3.5109") * t**2
    assert F("3.5109") * upper / 2 < F(".15")

    # Near the pure end, y <= 1/1000.
    l0, l1 = F(".065"), F(".068")
    assert f(l0)[1] < t and f(l1)[0] > upper + F(1, 1000)
    assert 2 - log((2 - l1) / l1)[0] / A(l0)[1] < F(".45")
    assert h(l0 / 400)[0] > F(".001")
    assert 2 + 2 * root(1 - l1 / 100)[0] > F("3.999")
    ratio = F("3.999") * (log(F(200))[0] + F(".995"))
    assert ratio > 4 * F(".64") * (log(400 / l0)[1] + 1)
    assert F(".45") - F(".64") < -F(".15")

    # y >= 1/4, with u<=t and f(d)=z>=t+3y/4.
    assert f(F(".27"))[1] < t + F(3, 16)
    for a, b, floor in (
        (F(".27"), F(".4"), F("1.33")),
        (F(".4"), F(".5"), F("1.24")),
        (F(".5"), F(1), F(1)),
    ):
        assert (b == 1 and floor == 1) or A(b)[0] > floor
        q0 = 2 * upper / (a * floor)
        assert q0 < 1
        margin = log(1 / (1 - q0**2))[1] / 2
        slack = margin * (1 / (2 - b) + 1 / a)
        assert 1 / floor + (1 / a + slack) / floor**2 < F("3.51")


@cache
def d_at(y, alpha):
    return inverse(T[0] + (1 - alpha) * y, T[1] + (1 - alpha) * y)


def certify(y, end, lo=F(0), hi=F(1, 4), depth=0):
    """Certify a rectangle in (y,alpha) with u=t-alpha*y."""
    assert depth < 36
    d = d_at(y, hi)[0]
    D = d_at(end, lo)[1]
    u = T[0] - end * hi
    q = 1 - inverse(y, y)[0] / D
    assert 0 < d <= D < 1 and u > 0 and 0 < q < 1
    v, V = (d / (2 - d)) ** 2, (D / (2 - D)) ** 2
    r = 1 - q**2
    first = f(V)[1] - f(v * r)[0]
    second = LOG2[1] - f(r)[0]
    assert first > 0 and second > 0
    if (2 - d) * first + D * second < 2 * F("3.51") * u**2:
        return 1
    if (end - y) > end * (hi - lo):
        m = (y + end) / 2
        return certify(y, m, lo, hi, depth + 1) + certify(m, end, lo, hi, depth + 1)
    m = (lo + hi) / 2
    return certify(y, end, lo, m, depth + 1) + certify(y, end, m, hi, depth + 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bounds()
    leaves = certify(F(1, 1000), F(1, 4))
    print("Both tails and", leaves, "closed rectangles verified.")

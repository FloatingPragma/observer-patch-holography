"""Rational bounds on the two single responses and the independent pair."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path

EXIT = run_path(str(Path(__file__).with_name("discrimination.py")))


def interval(x):
    return x if isinstance(x, tuple) else (F(x), F(x))


def add(x, y):
    return tuple(a + b for a, b in zip(interval(x), interval(y), strict=True))


def mul(x, y):
    ends = [a * b for a, b in product(interval(x), interval(y))]
    return min(ends), max(ends)


def sub(x, y):
    return add(x, mul(-1, y))


def div(x, y):
    a, b = interval(y)
    assert a > 0
    return mul(x, (1 / b, 1 / a))


def sqrt(x):
    a, b = interval(x)
    scale = 10**16

    def lower(t):
        return F(isqrt(t.numerator * scale**2 // t.denominator), scale)

    return lower(a), lower(b) + F(1, scale)


def inside(x, low, high):
    a, b = interval(x)
    assert F(low) < a <= b < F(high), (float(a), float(b), low, high)


def chance(bias):
    return div(add(1, bias), 2)


def response(s, d, sine, cosine):
    assert sine**2 + cosine**2 == 1
    c, b = mul(d, cosine), mul(s, sine)
    prior = chance(div(mul(d, sine), mul(s, cosine)))
    return c, b, prior, chance(add(b, c)), chance(sub(b, c))


def enumerate_pair(c1, d1, c2, d2):
    """Verify the three-symbol control by testing every ordered pair."""
    masses = [div(sub(1, d2), 2), div(sub(d2, d1), 2), div(add(1, d1), 2)]
    signed = [div(mul(-1, c2), 2), div(sub(c2, c1), 2), div(c1, 2)]
    left = [add(w, h) for w, h in zip(masses, signed, strict=True)]
    right = [sub(w, h) for w, h in zip(masses, signed, strict=True)]
    for p in left + right:
        inside(p, 0, 1)
    # Symbols A,M,C. The first decoder accepts C, the second M and C.
    for target, actual in (
        (chance(add(d1, c1)), left[2]),
        (chance(sub(d1, c1)), right[2]),
        (chance(add(d2, c2)), add(left[1], left[2])),
        (chance(sub(d2, c2)), add(right[1], right[2])),
    ):
        inside(sub(target, actual), "-1e-12", "1e-12")
    bias = 0
    for i, j in product(range(3), repeat=2):
        diff = sub(mul(left[i], left[j]), mul(right[i], right[j]))
        if i + j >= 3:
            assert diff[0] > 0
            bias = add(bias, diff)
        else:
            assert diff[1] < 0
    return bias


def optimum(s, d):
    """The negative root gives the sharp choice of two binary queries."""
    x = (F("-.300192515"), F("-.300192513"))

    def curvature_gap(t):
        return sub(
            (1 - t * t) / (1 - 2 * t * t) ** 2, add(add(1, mul(s, s)), mul(2 * t, s))
        )

    assert x[0] > -s[0] and 2 * x[0] ** 2 < 1
    assert curvature_gap(x[0])[0] > 0 > curvature_gap(x[1])[1]
    length = sqrt(add(add(1, mul(s, s)), mul(2, mul(s, x))))
    cosine = sqrt(sub(1, mul(x, x)))
    y = div(mul(s, cosine), length)
    inside(y, ".79236948", ".79236951")
    bias = mul(d, sub(length, mul(mul(s, x), cosine)))
    inside(bias, ".36927912", ".36927915")


def main():
    # Reuse the entropy equation and the log bounds for the pure overlap.
    a = EXIT["root"]("0.01671167040255711", "0.01671167040255713", 1, 0, 1)
    s = sub(1, mul(2, a))
    d = sqrt(sub(1, mul(s, s)))
    pair = sqrt(sub(1, mul(mul(s, s), mul(s, s))))
    c1, d1, p1, l1, r1 = response(s, d, F(-7, 25), F(24, 25))
    c2, d2, p2, l2, r2 = response(s, d, F(4, 5), F(3, 5))
    for value, estimate in zip(
        (p1, l1, r1, p2, l2, r2),
        (".461319", ".487741", ".241618", ".676829", ".963544", ".809717"),
        strict=True,
    ):
        inside(sub(value, F(estimate)), "-0.0000005", "0.0000005")
    classical = add(mul(c2, add(1, d1)), mul(c1, sub(d2, d1)))
    inside(sub(enumerate_pair(c1, d1, c2, d2), classical), "-1e-8", "1e-8")
    inside(chance(classical), ".68456146", ".68456147")
    inside(chance(pair), ".67828260", ".67828261")
    gap = sub(chance(classical), chance(pair))
    inside(gap, ".00627885", ".00627886")
    assert gap[0] > 3 * F(".002")
    optimum(s, d)
    print(
        "Two single settings. Classical pair optimum at least 0.68456146. Pure optimum below 0.67828261."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

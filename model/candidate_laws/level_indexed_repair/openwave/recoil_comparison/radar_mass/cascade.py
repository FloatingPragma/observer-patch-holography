"""Two elastic reversals on equal free targets, including a massive projectile."""

from fractions import Fraction as F
from itertools import product
from math import isqrt


def reverse(u, v, target=F(1)):
    """Original-axis normalized projectile components and measured target Doppler factor."""
    doppler = (target + u) / (target + v)
    out_plus = u + target * (1 - doppler)
    out_minus = v + target * (1 - 1 / doppler)
    assert out_plus * out_minus == u * v
    assert (out_minus, out_plus) == (u / doppler, doppler * v)
    if u > v:
        assert (out_minus > out_plus) == (u * v < target**2)
    return doppler, out_minus, out_plus


def infer(d, s):
    assert d > 1 and s > 1
    v = (2 - 1 / d - s) / (d * s - 1)
    u = d * (1 + v) - 1
    if v < 0:
        raise ValueError("The two readings exclude an elastic same-target reversal.")
    return u, v


def interval(d_interval, s_interval):
    """Safe outer bounds after clipping impossibly negative backward momentum."""
    dlo, dhi = d_interval
    slo, shi = s_interval
    assert 1 < dlo <= dhi and 1 < slo <= shi
    lo, hi = 2 - 1 / dlo - shi, 2 - 1 / dhi - slo
    if hi < 0:
        raise ValueError("Even the upper deficit bound is negative.")
    vlo = max(F(0), lo / (dhi * shi - 1))
    vhi = hi / (dlo * slo - 1)
    ulo, uhi = dlo * (1 + vlo) - 1, dhi * (1 + vhi) - 1
    return (ulo + vlo) / 2, (uhi + vhi) / 2, ulo * vlo, uhi * vhi


def root_up(q, digits=6):
    scale = 10**digits
    z = isqrt(q.numerator * scale**2 // q.denominator)
    return F(z if F(z, scale) ** 2 == q else z + 1, scale)


def verify():
    for u, v in product(
        map(F, ("1/5", "3/4", "1", "7/3")), map(F, ("0", "1/16", "1/8", "1/4"))
    ):
        if u <= v:
            continue
        d, a, b = reverse(u, v)
        s, _, _ = reverse(a, b)
        assert infer(d, s) == (u, v)
        assert (s == 2 - 1 / d) == (u * v == 0)
    # A target as heavy as the projectile stops it. A heavier projectile goes forward.
    assert reverse(F(2), F(1, 2))[1:] == (1, 1)
    _, a, b = reverse(F(3), F(1, 2))
    assert a < b

    d, a, b = reverse(F(1), F(1, 16))
    s = reverse(a, b)[0]
    assert (d, s, 2 - 1 / d - s) == (F(32, 17), F(833, 608), F(15, 152))
    assert a * b == F(1, 16)
    fake = reverse(a, b, F(13, 17))[0]
    assert fake == F(47, 32) == 2 - 1 / d
    assert reverse(F(1), F(1, 16), F(13, 17))[0] == F(32, 15)

    # Two truly null shots. Losing event pairing makes a timelike projectile appear.
    D = [F(2), F(4)]
    S = [F(3, 2), F(7, 4)]
    assert all(infer(x, y)[1] == 0 for x, y in zip(D, S))
    mean_D, mean_S = sum(D) / 2, sum(S) / 2
    assert 2 - 1 / mean_D - mean_S == F(1, 24)
    fake_u, fake_v = infer(mean_D, mean_S)
    assert fake_u * fake_v == F(21, 31**2)

    eps = F(1, 10000)
    for m2, x, y in ((F(1, 16), d, s), (0, F(2), F(3, 2))):
        elo, ehi, lo, hi = interval((x - eps, x + eps), (y - eps, y + eps))
        assert lo <= m2 <= hi and elo > 0 and ehi >= elo
        if m2:
            assert lo > 0
        else:
            assert lo == 0
        print(
            f"At D1={x}, D2={y}, ±0.0001 in D, the upper mass ratio is {float(root_up(hi)):.6f}."
        )
    try:
        interval((F(2) - eps, F(2) + eps), (F(8, 5) - eps, F(8, 5) + eps))
    except ValueError:
        return
    raise AssertionError("The impossible positive second stretch must fail.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()

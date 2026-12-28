"""Exact controls for three recoil readings and a held reversal of the target order."""

from fractions import Fraction as F
from itertools import product


def recoil(m, u, v):
    """The nontrivial collinear elastic branch for an initially resting target."""
    assert m > 0 and u > v >= 0 and u * v < m * m
    return (m + u) / (m + v)


def infer(d, x, s):
    assert min(d, x, s) > 1
    k = (1 + (x - 1) / d - s) / ((d - 1) * (s + 1 / d))
    assert 0 <= k < 1
    u = (x - 1 + k) / (1 - k)
    v = k / (1 - k)
    a = (u - d * v) / (d - 1)
    assert a > 0
    return a, u, v


def enclose(dates, tolerance):
    """Independent additive uncertainties on each *derived* positive Doppler factor."""
    (dl, dh), (xl, xh), (sl, sh) = [(x - tolerance, x + tolerance) for x in dates]
    assert min(dl, xl, sl) > 1
    nl, nh = 1 + (xl - 1) / dh - sh, 1 + (xh - 1) / dl - sl
    if nh < 0:
        return None
    kl = max(F(0), nl) / ((dh - 1) * sh + 1 - 1 / dh)
    kh = nh / ((dl - 1) * sl + 1 - 1 / dl)
    assert kh < 1
    mu2lo = kl * (xl - 1 + kl) / (1 - kl) ** 2
    mu2hi = kh * (xh - 1 + kh) / (1 - kh) ** 2
    ratios = [
        (r - k) / (1 - k)
        for r, k in product(((xl - 1) / (dh - 1), (xh - 1) / (dl - 1)), (kl, kh))
    ]
    return (mu2lo, mu2hi), (min(ratios), max(ratios))


def main():
    count = 0
    for a, b, u, v in product(
        map(F, (1, 2, 3)),
        [F(13, 17), F(1), F(3)],
        map(F, (1, 2, 3)),
        [F(0), F(1, 64), F(1, 32), F(1, 16)],
    ):
        d, x = recoil(a, u, v), recoil(b, u, v)
        s = recoil(b, u / d, d * v)
        assert infer(d, x, s) == (a / b, u / b, v / b)
        comparison = 1 + (x - 1) / d - s
        assert (comparison == 0) == (u * v == 0)
        assert (comparison > 0) == (u * v > 0)
        am, um, vm = infer(d, x, s)
        assert recoil(am, um / x, vm * x) == recoil(a, u / x, v * x)
        mass2, ratio = enclose((d, x, s), F(1, 10**6))
        assert mass2[0] <= u * v / b**2 <= mass2[1]
        assert ratio[0] <= a / b <= ratio[1]
        count += 1
    d, x, s = F(32, 17), F(32, 15), F(47, 32)
    assert s == 2 - 1 / d
    a, u, v = infer(d, x, s)
    assert (a, u * v, recoil(a, u / x, v * x)) == (
        F(17, 13),
        F(17, 52) ** 2,
        F(705, 544),
    )
    assert enclose((d, x, 1 + (x - 1) / d + F(1, 100)), F(1, 10**6)) is None
    print(
        f"{count} exact inverse and held-order checks. Unequal targets give a false equal-target null."
    )
    print(
        "Example: target ratio",
        a,
        "projectile mass / B",
        F(17, 52),
        "held Doppler factor",
        F(705, 544),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

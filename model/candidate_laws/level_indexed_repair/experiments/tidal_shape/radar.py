"""Rational checks of a synthetic three-shell radar test. No archived times."""

from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path

sweep = run_path(str(Path(__file__).with_name("one_ray.py")))["integral"]


def launch(plus, minus, ray):
    """Ratios of three local frequencies, allowing a common unknown gain."""
    cosine = (plus + minus - 2 * ray) / (minus - plus)
    assert 0 < cosine < 1
    return 1 - cosine**2


def excess(inner, outer, s2, h, mass, n=6):
    """Enclose (oblique minus radial round trip)/s² for lambda = 0."""
    assert 0 < s2 < 1 and 1 <= inner < outer and 0 < 3 * mass < 1
    assert h**2 * (1 - 2 * mass) == 1
    # z=1/R, W=h² z²(1-2Mz) increases from the outside to W_A=1.
    lo, hi = 1 / outer, 1 / inner
    value = Q(0)
    for k in range(n):
        moment = sum(
            comb(k, j) * (-2 * mass) ** j
            * (hi ** (2 * k + j + 1) - lo ** (2 * k + j + 1))
            / (2 * k + j + 1)
            for j in range(k + 1)
        )
        coeff = Q(2 * comb(2 * k + 2, k + 1), 4 ** (k + 1))
        value += coeff * h * (s2 * h**2) ** k * moment
    # All omitted coefficients of 2[(1-x)^(-1/2)-1]/x are in (0,1].
    return value, value + h * (hi - lo) * s2**n / (1 - s2)


def check():
    # A visitor at v=3/5 measures the three simultaneous pilots.
    cosine = Q(1599, 1601)
    for gain in (1, Q(5, 7), 9):
        s2 = launch(gain * Q(1, 2), gain * 2, gain * (5 - 3 * cosine) / 4)
        assert s2 == Q(80, 1601) ** 2

    # Independent radius ratios and W from local readings. Fit W=a z²+d z³+q.
    a, c, b = Q(1), Q(4, 3), Q(2)
    wc, wb = Q(343, 576), Q(181, 648)
    x, y = 1 / c, 1 / b
    det = (x**2 - 1) * (y**3 - 1) - (x**3 - 1) * (y**2 - 1)
    coeff = ((wc - 1) * (y**3 - 1) - (wb - 1) * (x**3 - 1)) / det
    d = ((wb - 1) * (x**2 - 1) - (wc - 1) * (y**2 - 1)) / det
    h = Q(10, 9)
    mass = -d / (2 * coeff)
    assert coeff == h**2 and 1 - coeff - d == 0 and mass == Q(19, 200)

    p, r = excess(a, c, s2, h, mass), excess(c, b, s2, h, mass)
    total = p[1] + r[1]
    assert (p[0] + r[0], total) == excess(a, b, s2, h, mass)
    assert Q("0.00069460669") < p[0] * s2 < p[1] * s2 < Q("0.00069460670")
    assert Q("0.00069413508") < r[0] * s2 < r[1] * s2 < Q("0.00069413509")
    root = Q(998, 1000)
    assert root**2 <= 1 - s2 * max(1, wb + total**2)
    chi = root * (1 + root) / 2
    ratio = b**2 * max(p[1], r[1]) / (chi * min(p[0], r[0]))
    k = h * max(abs(3 * mass - a), abs(3 * mass - b))
    gamma = 3 * s2 * total * (6 + 4 * ratio) * (k + b**2 * total) / chi**2
    assert gamma < Q(382, 1000)
    print("contraction below", float(gamma))
    for j, (lower, upper) in enumerate((p, r), 1):
        print("segment", j, "round trip excess", float(lower * s2), float(upper * s2))

    # Held readings. No angular sweep or independent pulse ratio entered the fit.
    acceleration = mass / c**2
    assert acceleration == Q(171, 3200)
    assert b**2 * wb == Q(181, 162)
    t = Q(1, 2)
    low, high = sweep(t, a, b, 20, h, mass)
    assert Q("0.30218310") < t * low < t * high < Q("0.30218311")
    assert t * sweep(t, a, b, 20, Q(1), Q(0))[1] < Q(271, 1000)
    print("acceleration", acceleration, "held sweep", float(t * low), float(t * high))

    # h -> beta h preserves W. Extra radial waits can conceal the wrong scale.
    beta = Q(3, 2)
    assert 1 / beta**2 - 1 < 0 and acceleration / beta**2 == Q(19, 800)
    for target in (p[0], p[1], p[0] + r[0], total):
        wait = (beta - 1) * s2 * target
        assert wait > 0 and (beta * s2 * target - wait) / s2 == target


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

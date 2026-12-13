"""Phase unwrapping from equal and unequal charges on the same bridge."""

from fractions import Fraction as Q
from math import pi, sin, sqrt

from ...research.common_source import price
from ...research.free_records.box import cli
from ...source import check_chart


def intervals():
    # Conditional tolerances on the three probabilities, with the two
    # nontrivial displayed centres padded by one extra part per billion.
    err = Q(1001, 10**9)
    p = Q(499996272, 10**9)
    odd = Q(497052708, 10**9)
    x = (1 - 2 * odd - 2 * err) / (2 * (p + err))
    y = (1 - 2 * odd + 2 * err) / (2 * (p - err))
    assert 0 < x < y
    assert (1 + Q(17, 10**6)) ** 2 < 1 + x * x
    assert 1 + y * y < (1 + Q(18, 10**6)) ** 2
    z = [(p - err) * (1 + x * x), (p + err) * (1 + y * y)]
    assert max(abs(a - Q(1, 2)) for a in z) < Q(16, 10**6)
    # Given the equal-charge result, any rival lies within 2 ppm radians
    # of an odd multiple of pi/4. Bound the offset of the detuned angle.
    lower = (3 * Q(785, 1000) - Q(2, 10**6)) * Q(17, 10**6) - Q(2, 10**6)
    upper = 1000 * Q(22, 7) * Q(18, 10**6) + Q(2, 10**6)
    assert lower > Q(38, 10**6) and upper < Q(57, 1000)
    assert 1 - Q(2, 3) * upper**2 > Q(99, 100)
    # |p_equal-1/2| <= 1e-6 implies |delta| < 1.001e-6 using
    # sin(2|delta|)/2 >= |delta| - (2/3)|delta|^3 near zero.
    tol = Q(1001, 10**9)
    assert tol - Q(2, 3) * tol**3 > Q(1, 10**6)
    g = [pi / 4 - float(tol), pi / 4 + float(tol)]
    chi = [2 * float(x) * g[0], 2 * float(y) * g[1]]
    return dict(
        max_g_in_pi=1000,
        g=g,
        chi=chi,
        ratio=[float(x), float(y)],
        normalized_transfer=list(map(float, z)),
        alternative_offset=[float(lower), float(upper)],
    )


def read(mounted=False):
    info = check_chart(mounted)
    same = price.pulse(1, 2, 0)[0]
    p, o = price.pulse(0, 1, 0)
    assert (
        abs(same - 0.5) < 1e-13
        and abs(p - 0.499996272) < 1e-9
        and abs(o - 0.497052708) < 1e-9
    )
    ratio = (1 - 2 * o) / (2 * p)
    g = pi / 4
    chi = 2 * g * ratio
    w = g * sqrt(1 + ratio**2)
    assert abs((sin(w) * g / w) ** 2 - p) < 1e-12
    # An arbitrarily long branch can approach both comparisons.
    frac = Q(sqrt(1 + ratio**2) - 1).limit_denominator(10000000)
    s = 1 + 4 * frac.denominator
    alias = sin(s * w) ** 2 / (1 + ratio**2)
    assert s > 4000 and abs(alias - p) < 1e-6
    return dict(
        manifest=info["manifest_sha256"],
        bridge=[16, 12],
        equal=same,
        transfer=p,
        odd=o,
        g=g,
        chi=chi,
        intervals=intervals(),
        long_branch=dict(multiplier=s, transfer=alias, odd=0.5 - ratio * alias),
    )


if __name__ == "__main__":
    cli(read, __file__)

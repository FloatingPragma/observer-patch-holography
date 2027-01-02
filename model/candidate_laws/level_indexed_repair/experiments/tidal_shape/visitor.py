"""Exact synthetic controls for the shape, release, pulse and bearing test."""

from fractions import Fraction as F
from math import isqrt


def visitor(f2, fa, v, u2):
    """Generate a contrast from two timelike tides, before doing the inversion."""
    assert 0 < abs(v) < 1 and u2 > 0 and f2 > 0
    gamma2 = 1 / (1 - v * v)
    # Tides are multiplied by R^2. The two static tangential tides agree.
    longitudinal = -fa
    transverse = gamma2 * (-fa - v * v * (1 - f2))
    omega2 = u2 * gamma2 * (1 - v) ** 2
    return (1 + v) / (1 - v), (transverse - longitudinal) / omega2


def recover(x, contrast, u2, f2):
    """U^2, F^2 and visitor readings. No static clock ratio or force."""
    if x == 1 or x <= 0 or u2 <= 0 or f2 <= 0:
        raise ValueError("Need a moving visitor and positive scales")
    j = -4 * u2 * contrast / (x - 1) ** 2
    return j, f2 + j - 1


def checks_local():
    count = 0
    for f2 in [F(1, 4), F(1), F(25, 16)]:
        for fa in [F(-1, 3), F(0), F(1, 10), f2]:
            for v in [F(-3, 5), F(1, 3), F(4, 5)]:
                for u2 in [F(49, 4), F(2)]:
                    x, contrast = visitor(f2, fa, v, u2)
                    j, pull = recover(x, contrast, u2, f2)
                    assert pull == fa and 1 - j == f2 - fa
                    count += 1
    try:
        recover(F(1), F(0), F(2), F(1))
    except ValueError:
        pass
    else:
        raise AssertionError("Rest alone gives no contrast")
    # Same P, hence the same optical paths, even with opposite releases.
    signs = []
    for f in (F(4, 5), F(6, 5)):
        a = f - 1
        x, contrast = visitor(f * f, f * a, F(3, 5), F(2))
        j, pull = recover(x, contrast, F(2), f * f)
        assert (1 - j) / f == 1 and f - a == 1
        signs.append(pull)
    assert signs == [F(-4, 25), F(6, 25)]
    print(count, "local inversions and opposite-release control")


def family():
    # Independent terms that appear as 1/r and r^2 in the static account.
    for m in [F(1, 16), F(1, 8)]:
        for lam in [F(-1, 128), F(0), F(1, 128)]:
            for r in (1, 2, 4):
                f2 = 1 - 2 * m / r - lam * r * r
                # Compute initial acceleration from the radial derivative of F^2.
                derivative = 2 * m / (r * r) - 2 * lam * r
                x, k = visitor(f2, r * derivative / 2, F(-1, 2), F(7))
                j, pull = recover(x, k, F(7), f2)
                assert j * r / 3 == m
                assert (1 - f2 - 2 * j / 3) / (r * r) == lam
                assert -pull / r == -m / (r * r) + lam * r
    print("18 shell checks, including a nonzero background term")


def roots(a):
    assert a > 0
    unit = 1 << 220
    i = isqrt((a.numerator * unit**2) // a.denominator)
    assert i > 0
    return F(i, unit), F(i + 1, unit)


def integrand(z, e):
    # The signed change of direction, measured in the plane of the track.
    u = e * z
    f2 = 1 - 2 * u
    lo, hi = roots(f2)
    d, h = roots(1 - 2 * e - z * z * f2 / 4)
    return ((1 - (1 - 3 * u) / lo) / (2 * h), (1 - (1 - 3 * u) / hi) / (2 * d))


def bending(e, panels=128):
    # On [1/2,1] both positive factors increase with z. Directed rounding
    # keeps the sums small even when the deficit is far below binary64 epsilon.
    unit = 1 << 190
    lower, upper = 0, 0
    for i in range(panels + 1):
        z = F(1, 2) + F(i, 2 * panels)
        a, b = integrand(z, e)
        assert 0 < a < b
        if i < panels:
            lower += int(unit * a)
        if i > 0:
            upper += int(unit * b) + 1
    return F(lower, 2 * panels * unit), F(upper, 2 * panels * unit)


def release(e):
    assert 0 < e <= F(1, 8)
    f_a2 = 1 - 2 * e
    f_b2 = 1 - e
    # Radial geodesic from rest at B. Local squared speed at A.
    v2 = (f_b2 - f_a2) / f_b2
    assert v2 == e / (1 - e)
    # Independently compare stationary intervals and an outward ray.
    n2 = f_b2 / f_a2
    sine_ratio2 = f_b2 / (4 * f_a2)
    assert 4 * sine_ratio2 == n2 == 1 / (1 - v2)
    assert (1 + e / 2) ** 2 < n2 < (1 + 2 * e / 3) ** 2
    assert v2 > e
    assert 1 / (1 + v2) * v2 == e
    # The release is above a square-root threshold. A one-bit comparator
    # on opposed frequencies can distinguish it from zero on arrival.
    root, _ = roots(e)
    gate = (1 + root) / (1 - root)
    assert ((gate - 1) / (gate + 1)) ** 2 < v2
    # The integrand of the proper transit time after y=2 sin^2(t)
    # is 4 sin^2(t) / sqrt(e). Compare the squared derivative first.
    for y in (F(5, 4), F(3, 2), F(7, 4)):
        assert (4 * y * (2 - y)) / (e * (2 / y - 1)) == 4 * y * y / e
    lo, hi = bending(e)
    assert 3 * e / 8 < lo < hi < 3 * e / 4
    print(
        "m/R",
        e,
        "v^2",
        v2,
        "clock ratio squared",
        n2,
        "bend / (m/R)",
        float(lo / e),
        float(hi / e),
    )


def check():
    checks_local()
    family()
    for p in [3, 7, 14, 40, 80]:
        e = F(1, 2**p)
        release(e)
        assert e * (2 ** (p + 2)) / 2 == 2
    # Exact Doppler relation at either orientation. Inward speed is positive.
    for v in [F(1, 3), F(1, 12), F(1, 2**40)]:
        x = (1 + v) / (1 - v)
        assert (x + 1) ** 2 / (4 * x) == 1 / (1 - v * v)
        assert x - 1 > 2 * v


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

"""Conditional sky comparisons, synthetic rational controls only."""

from fractions import Fraction as Q
from math import isqrt


def root(x):
    if x < 0:
        raise ValueError("Negative squared quantity.")
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x  # The test geometries have rational marker radii.
    return y


def read(station, probe):
    """The three entries are 1-cos(angle) on pairs (+,-), (+,3), (-,3)."""
    if station[0] != 2 or sum(station[1:]) != 2:
        raise ValueError("Need a radial pair and a third ray.")
    for a, b, c in (station, probe):
        if min(a, b, c) <= 0 or max(a, b, c) > 2:
            raise ValueError("Need three distinct rays.")
        x, y, z = 1 - a, 1 - b, 1 - c
        if 1 + 2 * x * y * z < x * x + y * y + z * z:
            raise ValueError("Inconsistent sky.")
    x, y, z = (s / p for s, p in zip(station, probe, strict=True))
    g = x * (y + z) ** 2 / (4 * y * z)
    if g < x or x <= 1:
        raise ValueError("Need resolved transverse motion.")
    return g, x - 1


def transfer(start, end):
    # Squared radius ratio, squared rate ratio and squared light sine ratio.
    a, b = start
    c, d = end
    return b / d, a / c, a * d / (c * b)


def calibrate(first, second):
    """Two observed ratios from A, with distinct ordered outer markers."""
    r, s = root(first[0]), root(second[0])
    if not 1 < r < s:
        raise ValueError("Need two distinct outer radii.")
    x = (first[1] - 1) / (1 - 1 / r)
    y = (second[1] - 1) / (1 - 1 / s)
    ell = (x - y) / ((s - r) * (1 + s + r))
    h = x + ell * r * (r + 1)
    total = 1 + h + ell
    if total <= 0:
        raise ValueError("No static normalization.")
    return h / (2 * total), ell / total


def held(m, lam, radius2):
    # Withhold the third ray at D. Its radial pair supplies radius only.
    r = root(radius2)
    n2 = (1 - 2 * m / r - lam * r * r) / (1 - 2 * m - lam)
    if n2 <= 0:
        raise ValueError("Outside the static band.")
    return n2, n2 / radius2, -m / radius2 + lam * r


def enclose(station, probe, error, tilt):
    """Bounds from absolute 1-cos errors and radial unit-vector errors."""
    if error < 0 or not 0 <= tilt < 1 or min(*station, *probe) <= error:
        raise ValueError("Unresolved sky separations.")
    lo = [(s - error) / (p + error) for s, p in zip(station, probe, strict=True)]
    hi = [(s + error) / (p - error) for s, p in zip(station, probe, strict=True)]
    a, b = lo[1] / hi[2], hi[1] / lo[2]

    def f(t):
        return (2 + t + 1 / t) / 4

    lower = lo[0] * f(max(a, min(1, b))) / (1 + tilt) ** 2
    upper = hi[0] * max(f(a), f(b)) / (1 - tilt) ** 2
    p = (lo[0] - 1 - 4 * tilt * upper, hi[0] - 1 + 4 * tilt * upper)
    if p[0] <= 0:
        raise ValueError("Unresolved transverse motion.")
    return (lower, upper), p


def ratios(first, second):
    (a, b), (c, d) = first
    (e, f), (g, h) = second
    return (c / h, d / g), (a / f, b / e), (a * g / (d * f), b * h / (c * e))


def sky(g, p):
    # g=gamma^2, p=transverse momentum squared per unit rest mass.
    # Boost each actual wave covector into a moving tetrad. Choose
    # a transverse ray normal to the orbital plane for this example.
    radial = root(1 - (1 + p) / g)
    station, probe = [], []
    rays = ((1, 0), (-1, 0), (0, 1))  # radial and out-of-plane components
    for i, j in ((0, 1), (0, 2), (1, 2)):
        a, b = rays[i]
        c, d = rays[j]
        station.append(Q(1 - a * c - b * d))
        # Spatial dot in the moving frame. The radial direction projected
        # into the boost direction has squared component radial² / v².
        v2 = 1 - 1 / g
        dot = (
            a * c * (1 - radial**2 / v2)
            + b * d
            + g * (a * radial - v2) * (c * radial - v2) / v2
        )
        probe.append(1 - dot / (g * (1 - radial * a) * (1 - radial * c)))
    return station, probe


def check():
    m, lam, energy2, momentum2 = Q(15, 163), Q(5, 163), Q(242, 163), Q(1, 2)

    def w(r):
        return 1 - 2 * m / r - lam * r * r

    # The same outgoing track can cross the entire band. W has its maximum
    # at (m/lam)^(1/3). There W < 1 - 3 lam. This bounds the turn condition.
    assert (1 - 3 * lam) * (1 + momentum2) < energy2
    assert min(w(Q(1)), w(Q(3))) > 0
    rows, bounds = [], []
    for r in map(Q, (1, 2, 3)):
        g, p = energy2 / w(r), momentum2 / r**2
        pair = sky(g, p)
        assert read(*pair) == (g, p)
        rows.append(read(*pair))
        bounds.append(enclose(*pair, Q(1, 10**6), Q(1, 10**6)))

    ab, ac, bc = [transfer(rows[i], rows[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
    assert tuple(x * y for x, y in zip(ab, bc, strict=True)) == ac
    assert ab == (4, 1, Q(1, 4))
    assert ac == (9, Q(27, 32), Q(3, 32))
    for (a, b), truth in zip(ratios(bounds[0], bounds[2]), ac, strict=True):
        assert a < truth < b and b - a < Q(1, 100)
    print("A to C squared ratios", *ac)
    print(
        "Enclosed squared sine ratio",
        *(float(x) for x in ratios(bounds[0], bounds[2])[2]),
    )

    # The fourth marker withholds everything except the angle between radial
    # rays in the probe frame. Their normalized spatial dot gives 1-2/(1+p).
    x = Q(3, 2)
    angle = 2 / (1 + momentum2 / x**2)
    radius2 = rows[0][1] / (2 / angle - 1)
    recovered = calibrate(ab, ac)
    assert recovered == (m, lam)
    n2, sine2, release = held(*recovered, radius2)
    assert n2 == w(x) / w(Q(1))
    assert sine2 == (w(x) / (9 * x**2)) / (w(Q(1)) / 9)
    assert release == (-2 * m / x**2 + 2 * lam * x) / 2
    print("D: squared pulse and sine ratios, signed release", n2, sine2, release)

    # A radial kick before C preserves angular momentum. It spoils the
    # spacing and light forecasts together while all three ratios compose.
    p = rows[2][1]
    kicked = read(*sky((1 + p) / (1 - Q(1, 2) ** 2), p))
    bad = transfer(rows[0], kicked)
    assert bad[0] == ac[0] and bad[1] != ac[1] and bad[2] != ac[2]
    assert (
        tuple(x * y for x, y in zip(ab, transfer(rows[1], kicked), strict=True)) == bad
    )
    assert sky(*rows[2])[1][0] == sky(*kicked)[1][0]
    print("With a kick the squared ratios become", *bad)

    # A conformal change preserves angles. The predicted pulse spacing
    # differs when the local clock standards remain calibrated.
    factor = Q(5, 4)
    rival = (ac[0] * factor**2, ac[1] * factor**2, ac[2])
    assert rival[1] / rival[0] == ac[2] and rival[1] != ac[1]
    for p in (Q(0), Q(1, 10**8)):
        g = Q(4, 3) * (1 + p)
        try:
            enclose(*sky(g, p), Q(1, 10**6), Q(1, 10**6))
        except ValueError:
            continue
        raise AssertionError("Accepted unresolved transverse momentum.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

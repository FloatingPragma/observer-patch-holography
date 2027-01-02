"""Exact calibration and interval examples. Only the final angular quadrature uses floats."""

from fractions import Fraction as Q
from math import acos, cos, sqrt, fsum


def turns(m, background):
    return {r: 1 - 2 * m / r - background * r * r for r in map(Q, [1, 2, 3])}


def chord(f):
    def y(r):
        return (1 - f[r]) / r**2

    def slope(i, j):
        return (y(i) - y(j)) / (i**-3 - j**-3)

    a, c, b = map(Q, [1, 2, 3])
    return slope(b, c), slope(c, a)


def noisy(f, error, W):
    """Data intervals. Squared spatial factors have additive error, radii exact."""
    assert W >= 1
    a, c, b = map(Q, [1, 2, 3])

    def Z(r):
        lo, hi = (1, 1) if r == a else (1, W)
        return (
            (1 - hi**2 * (f[r] + error)) / r**2,
            (1 - lo**2 * (f[r] - error)) / r**2,
        )

    def mean(i, j):
        dx = j**-3 - i**-3
        assert dx > 0
        low = Q(3, 2) * (Z(j)[0] - Z(i)[1])
        high = Q(3, 2) * (Z(j)[1] - Z(i)[0] + (W**2 - 1) * (j**-2 - i**-2))
        q = [v / t for v in (low, high) for t in (dx, dx * W)]
        return min(q), max(q)

    low, high = mean(c, a)[0], mean(b, c)[1]
    assert low <= high
    j = [k / (c * w) for k in (low, high) for w in (1, W)]
    return (f[c] - error - 1 + min(j)) / c, (f[c] + error - 1 + max(j)) / c


def visibility():
    m = Q(1, 50)
    f = turns(m, 0)
    assert chord(f) == (2 * m, 2 * m)
    assert noisy(f, 0, Q(1)) == (m / 4, m / 4)
    lo, hi = noisy(f, Q(1, 100000), Q(100001, 100000))
    assert Q(49, 10000) < lo < m / 4 < hi < Q(51, 10000)
    print(
        "Synthetic release at C, true and bounded", float(m / 4), float(lo), float(hi)
    )
    # Missing middle ring and missing tangential sign, respectively.
    xb, xc, xa = Q(1, 27), Q(1, 8), Q(1)

    def fit(fn):
        return {r: f[r] - r * r * fn(r**-3) for r in f}

    bent = fit(lambda x: (x - xb) * (xa - x) / 8)
    assert bent[1] == f[1] and bent[3] == f[3] and min(bent.values()) > 0
    assert chord(bent)[0] > chord(bent)[1]
    invisible = fit(lambda x: (x - xb) * (x - xc) * (x - xa) / 8)
    assert invisible == f and (xc - xb) * (xc - xa) / 8 != 0
    # Missing radial sign. N=1-c*t*(1-t) on log-radius [0,1].
    for t in [Q(0), Q(1, 4), Q(3, 4), Q(1)]:
        lapse = 1 - t * (1 - t)
        H = (1 - 2 * t) / lapse
        e = -2 / lapse
        assert (H > 0) == (t < Q(1, 2)) and e < 0
        if t in (0, 1):
            assert lapse == 1


def shift(h):
    """Integrate the angular dependence of a shell by opposite rays, exactly."""
    if h:
        # tan(hb/2) = 1/3 and tan(hd/2) = 1/8
        cb, sb, cd, sd = Q(4, 5), Q(3, 5), Q(63, 65), Q(16, 65)
        L = (1 - cd) / (h * sb)

        def test(s):
            cs, ss = (1 - s * s) / (1 + s * s), 2 * s / (1 + s * s)

            def W(q):
                return (cs * (cd if q else 1) + q * ss * sd - cb) / (h * sb)

            return cs, [W(q) for q in (0, -1, 1)]
    else:
        b, d = Q(4), Q(2)
        L = d * d / (2 * b)

        def test(s):
            return 1, [(b * b - (s + q * d) ** 2) / (2 * b) for q in (0, -1, 1)]

    for index in range(6):
        F, (center, plus, minus) = test(Q(index, 50))
        assert min(center, plus, minus) > 0
        assert center - (plus + minus) / 2 == L * F
        if index:
            assert center - plus != L * F
    # Drop enclosure. A shell outside one ball loses the cancellation.
    F, (center, plus, minus) = test(Q(1, 4) if h else Q(3))
    assert center > 0 and min(plus, minus) < 0
    assert center - (max(plus, 0) + max(minus, 0)) / 2 != L * F
    return L


def calibration():
    # Entropies and area losses here are divided by pi throughout.
    # Test independently chosen compact quantities and an arbitrary common offset.
    eta, hbar = Q(5), Q(3, 2)
    for h in (0, Q(1, 8)):
        L = shift(h)
        for m in [Q(-1, 100), Q(0), Q(1, 50)]:
            for E in [Q(-3, 10), Q(0), Q(3, 5)]:
                area0 = Q(25)
                area1 = area0 - 8 * L * m
                s0 = Q(33)
                s1 = s0 - 2 * L * E / hbar
                assert (s0 - s1 == eta * (area0 - area1)) == (4 * eta * hbar * m == E)
            for background in (Q(-1, 50), Q(0), Q(1, 40)):
                g = turns(m, background)
                assert min(g.values()) > 0
                u, v = g[2] / g[1], g[3] / g[1]
                assert g[1] * (8 * (u - 1) - 3 * (v - 1)) == 4 * m
                for R, T in [(1, 2), (1, 3), (2, 3)]:
                    a, b = m / R**2 - background * R, m / T**2 - background * T
                    assert R**2 * T**2 * (T * a - R * b) == (T**3 - R**3) * m
                    if background and m == 0:
                        assert a and b and u != 1
                for z in (Q(1, 3), Q(1, 2), Q(7, 9)):
                    assert g[1] - z * z * (
                        1 - 2 * m * z - background / z**2
                    ) == 1 - z * z - 2 * m * (1 - z**3)


def ray():
    # z=cos(theta) makes the launch integrable without a singular endpoint.
    for a in (1 / 3, 1 / 2, 3 / 4):
        end = acos(a)
        coeff = (2 + a) * sqrt((1 - a) / (1 + a))
        n = 4096
        for mu in (-0.01, 0.0, 0.001, 0.02):

            def orbit(i):
                z = cos(i * end / n)
                return 1 / sqrt(1 - 2 * mu * (1 + z + z * z) / (1 + z))

            val = (
                fsum(
                    (1 if i in (0, n) else 4 if i % 2 else 2) * orbit(i)
                    for i in range(n + 1)
                )
                * end
                / (3 * n)
            )
            bound = 27 * mu**2 * end / (8 * (1 - 3 * abs(mu)) ** 2.5)
            assert -1e-12 <= val - end - coeff * mu <= bound + 1e-12
            if a == 0.5 and mu == 0.02:
                print("Example sweep, excess in radians", val, val - end)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    visibility()
    calibration()
    ray()
    print("Synthetic controls passed.")

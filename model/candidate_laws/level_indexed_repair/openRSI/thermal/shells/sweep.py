"""Check two local readings and one oblique comparison on synthetic shells."""

from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from runpy import run_path


def recover(d1, d2, s, r):
    # Verify the proposed positive cube root exactly.
    assert r > 1 and min(d1, d2, s) > 0 and r**3 * d2 * s**2 == d1
    n = r * s
    D = (r**2 - n**2) / (r**2 - 1)
    B = 2 + 2 / (r * (r + 1))
    omega = D + B * d1
    lam = omega - 1 - 2 * d1
    assert omega > 0
    assert n**2 == omega - 2 * d1 / r - lam * r**2
    return n, D, B, omega, lam


def release(d1, d2, s, r):
    n, D, B, omega, lam = recover(d1, d2, s, r)
    a1 = d1 - lam
    a2 = d2 - lam / s**2
    assert (a1 + lam) == n**2 * r * (a2 + lam / s**2)
    assert (a1 + lam) / omega == d1 / omega
    return a1, a2


def root(x):
    scale = 10**10
    k = isqrt(x.numerator * scale**2 // x.denominator)
    assert Q(k, scale) ** 2 <= x < Q(k + 1, scale) ** 2
    return Q(k, scale), Q(k + 1, scale)


def angle(q, m, n=2048):
    # Synthetic r=2, equal lapse. z=1/x. The optical factor is increasing.
    omega = 1 + Q(7, 3) * m
    lam = m / 3
    assert 0 < q < 1 and 0 <= 3 * m < omega
    lo = hi = 0
    for j in range(n + 1):
        z = Q(n + j, 2 * n)
        v = omega * z * z - 2 * m * z**3 - lam
        assert 0 < v <= 1
        a, b = root(q * q * omega / (1 - q * q * v))
        if j < n:
            lo += a
        if j > 0:
            hi += b
    return lo / (2 * n), hi / (2 * n)


def radar(m, n=1024):
    lo = hi = 0
    for j in range(n):
        x, y = 1 + Q(j, n), 1 + Q(j + 1, n)
        # Bound 1/x and x² separately, including across the maximum.
        vmin = 1 + 2 * m * (1 - 1 / x) - m * (y * y - 1) / 3
        vmax = 1 + 2 * m * (1 - 1 / y) - m * (x * x - 1) / 3
        assert 0 < vmin <= vmax
        lo += 1 / vmax
        hi += 1 / vmin
    return lo / n, hi / n


def discriminate():
    P = run_path(str(Path(__file__).resolve().with_name("pilots.py")))
    P["certify"](P["histories"]())
    pairs = []
    for key, *rows in P["FR"]["read"]():
        if key[3]:
            continue
        a, b = ([len(z) for z in rows[k][2][1]] for k in (3, 7))
        assert (a, b) == ([132, 180], [180, 132])
        pairs.append(key[0])
        whole = Q(a[1] * b[0], a[0] * b[1])
        assert whole == Q(225, 121)
    assert pairs == [False, True]
    error = Q(21, 19) ** 2
    high = P["HIGH"] ** 2 * error
    low = whole / error
    assert high < Q(123, 100) < Q(152, 100) < low
    print("Four local readings at 5% multiplicative error", float(high), float(low))


def check():
    discriminate()
    s = Q(1, 2)
    m = Q(1, 4)
    r = Q(2)
    d2 = m / 2
    n, D, B, omega, lam = recover(m, d2, s, r)
    assert (n, D, omega, lam) == (1, 1, Q(19, 12), Q(1, 12))
    assert release(m, d2, s, r) == (Q(1, 6), -Q(5, 24))
    assert m / omega == Q(3, 19)
    q0 = Q(1, 2)
    flat = angle(q0, Q(0))
    bent = angle(q0, m)
    assert bent[0] ** 2 > omega * flat[1] ** 2
    assert angle(Q(408, 1000), m)[1] < flat[0] < flat[1] < angle(Q(409, 1000), m)[0]
    small, large = radar(m)
    assert Q(959, 1000) < small < large < Q(960, 1000)
    assert Q(342, 1000) < bent[0] < bent[1] < Q(343, 1000)
    # Add a collar bump. Zero through second order at both ends, strictly
    # positive inside. Positivity of the ray denominator has a wide margin.
    assert q0 * q0 * (1 + m + Q(1, 64)) < 1
    assert 0 < (Q(3, 2) - 1) ** 3 * (2 - Q(3, 2)) ** 3 == Q(1, 64)
    # Sweep the other lapse ratios on a rational grid. Reconstruct them
    # from endpoint readings, with neither release used in the inversion.
    for i in range(1, 31):
        x = 1 + Q(i, 10)
        for j in range(1, 15):
            rate = Q(j, 10)
            if rate >= x:
                continue
            for mass in (Q(1, 32), Q(1, 4), Q(2)):
                u = rate / x
                outer = mass / (x * rate**2)
                _, A, b, w, L = recover(mass, outer, u, x)
                assert A > 0 and w == 1 + 2 * mass + L
                Z = mass / w
                assert b * Z < 1 and Z * A / (1 - b * Z) == mass
                inner_acc, outer_acc = release(mass, outer, u, x)
                assert inner_acc == mass - L and outer_acc * u**2 == mass / x**3 - L
                for f in (Q(1, 5), Q(1, 2), Q(4, 5)):
                    y = 1 + (x - 1) * f
                    V = w - 2 * mass / y - L * y**2
                    V0 = A + (1 - A) * y**2
                    assert V > V0 > 0
                    assert V - V0 == 2 * mass * (
                        (1 - 1 / y) - (y**2 - 1) / (x * (x + 1))
                    )
    print("synthetic target", tuple(map(float, flat)))
    print("sweep", tuple(map(float, bent)))
    print("radar", tuple(map(float, radar(m))))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

"""Two optical reconstructions from paired recoil bearings. No OPH kinematics assumed."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

interval = run_path(str(Path(__file__).with_name("oblique.py")))
Box = interval["Box"]
SCALE = interval["SCALE"]


def infer(a, b, u, v):
    # Positive interval test for the example with increasing optical radius
    # and declining lapse. u,v are the two squared sines at B.
    one = Box(1)
    s = a * a / (one + a * a)
    t = b * b / (one + b * b)
    assert s.hi < t.lo and (a * b).hi < SCALE
    y, z = s / u, t / v
    slope = (z - y) / (t - s)
    c2 = y - s * slope
    k = (a + b) * (a + b) / (Box(4) * (one - a * b))
    r2 = c2 - slope / k
    return c2, r2, (r2 / c2).sqrt()


def impact(g, a, b):
    p2 = g * g - 1
    transverse = p2 * (a * b / (a + b)) ** 2
    momenta = [(1 + 1 / t**2) * transverse for t in (a, b)]
    energies = [1 + (g - 1) * s / (a + b) for s in (b, a)]
    masses = [e * e - q for e, q in zip(energies, momenta, strict=True)]
    assert sum(energies) == 1 + g
    assert (1 / a + 1 / b) ** 2 * transverse == p2
    assert masses[0] == masses[1] > 0
    return masses[0], transverse, momenta


def main():
    a, b = F(1, 2), F(1)
    k1, k2 = F(9, 8), F(10, 3)
    # Forward readings from angular momentum and redshifted local energy.
    for g, rest2, k in [(3, F(1), k1), (2, F(10, 9), k2)]:
        m2, pt2, q = impact(g, a, b)
        assert m2 == rest2 and m2 / pt2 == k
        for i in range(101):
            x = F(i, 100)
            c2 = 1 + 3 * x
            r2 = c2 - F(63, 32) * x / k
            n2 = r2 / c2
            sines = [pt2 / (r2 * ((m2 + p) / n2 - m2)) for p in q]
            assert sines == [1 / (c2 * (1 + 1 / t**2) + F(63, 32) * x) for t in (a, b)]
        assert n2 == (F(9, 16) if g == 3 else F(1091, 1280))
        assert sines == [F(32, 703), F(32, 319)]
    e = F(1, 10**6)
    c, r, n = infer(*(Box(x - e, x + e) for x in (a, b, *sines)))
    for y, x in zip((c, r, n), (4, F(9, 4), F(3, 4)), strict=True):
        assert y.contains(x)
        print("enclosure", y.lo / SCALE, y.hi / SCALE)
    assert n.lo * 1000 > 749 * SCALE and n.hi * 1000 < 751 * SCALE
    assert F(1091, 1280) > F(92, 100) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

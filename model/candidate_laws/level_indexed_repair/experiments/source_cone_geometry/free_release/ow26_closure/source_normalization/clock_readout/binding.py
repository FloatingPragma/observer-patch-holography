"""Finite controls for the binding inequalities. The native evidence is in returns.py."""

from fractions import Fraction as Q
from itertools import combinations
from math import isqrt


def root_bounds(x):
    scale = 10**18
    k = isqrt((x.numerator * scale**2) // x.denominator)
    lo, hi = Q(k, scale), Q(k + 1, scale)
    assert lo * lo <= x < hi * hi
    return lo, hi


def secants():
    # Check the evolution identity including a possible imbalance of source profiles.
    r = Q(3, 2)
    lam = Q(1, 300)
    beta = r * (1 - 3 * lam * r * r) / 2

    def slope(y):
        return y / (2 * r) + beta / y

    def sec(x, y):
        return 1 / (2 * r) - beta / (x * y)

    for w, c, b, a in combinations([Q(i, 10) for i in range(4, 16)], 4):
        d = a + w - b - c
        change = slope(a) + slope(w) - slope(b) - slope(c)
        offset = (sec(a, b) - sec(c, w)) * (c - w)
        assert change == sec(a, b) * d + offset and offset > 0
        if d >= 0:
            assert a * a + w * w - b * b - c * c > 0


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    secants()
    # Three independent proper energies on the same thin layer at radius one.
    inputs = (Q(1, 10), Q(1, 12), Q(1, 20))
    proper = {
        s: sum((v for i, v in enumerate(inputs) if (1 << i) & s), Q(0))
        for s in range(8)
    }
    mass = {s: t - t * t / 2 for s, t in proper.items()}
    R = Q(2)
    chi = Q(1, 2)
    f2 = {s: 1 - 2 * m / R for s, m in mass.items()}
    n2 = {s: (1 - 2 * chi * m / R) / f2[s] for s, m in mass.items()}
    data = {s: root_bounds(1 / (n2[s] - chi)) for s in n2}
    faces = 0
    for i, j in combinations((1, 2, 4), 2):
        for s in (0, 7 - i - j):
            u, v, w = s + i, s + j, s + i + j
            assert mass[u] + mass[v] - mass[s] - mass[w] == proper[i] * proper[j] > 0
            assert data[s][0] + data[w][0] > data[u][1] + data[v][1]
            assert data[w][1] < min(data[u][0], data[v][0])
            assert n2[w] > max(n2[u], n2[v])
            # At the source radius itself the strict square-root test becomes equality.
            assert 1 - proper[s] + 1 - proper[w] == (1 - proper[u]) + (1 - proper[v])
            faces += 1
    assert faces == 6
    # An extra support cost in the joint preparation reverses the mass comparison.
    t = proper[3] + Q(1, 50)
    assert t - t * t / 2 > mass[1] + mass[2]
    # Changing only the common cosmological term keeps the transformed differences.
    for h in [Q(-1, 100), Q(1, 100)]:
        c = 1 - chi - h * (1 / chi**2 - chi)
        for m in mass.values():
            f = 1 - h - 2 * m / R
            n = (1 - h / chi**2 - 2 * m * chi / R) / f
            assert c > 0 and c / (n - chi) == f
            for z in (chi, Q(3, 4), Q(1)):
                assert 4 * f - z * z + 2 * m * z**3 / R + h > 0 and 8 - 2 * z**3 > 0
    print("Six binding controls. An unpriced joint support cost reverses the sign.")


if __name__ == "__main__":
    check()

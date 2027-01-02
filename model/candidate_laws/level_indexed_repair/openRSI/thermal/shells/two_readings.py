"""Two dimensionless readings predict eight stations at eleven purchases."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

BEAR = run_path(str(Path(__file__).with_name("bearings.py")))
combine = BEAR["combine"]
STATIONS = tuple(BEAR["ROWS"])


def allowed(t, rho):
    return 0 < t < rho <= F(4, 9) or t > rho >= F(9, 4)


def inversion(s):
    return (13 * s + 2) / (13 * s - 2)


def slope(y, z):
    return (z - y) / (y + z)


def from_station(rows, i, early, late):
    k, ell = [], []
    for j, d in [(3, early), (7, late)]:
        n = rows[j][i]
        k.append(n * d)
        ell.append(n * (1 + 2 * d))
    return inversion(slope(*ell)), inversion(slope(*k))


def from_pair(n, u, v):
    assert u > 0 and v > 0
    ratio = F(n[40], n[19])
    return ratio * v / u, ratio * (1 + 2 * v) / (1 + 2 * u)


def contrast(x, y, z):
    return ((y - x) - (z - y)) / (z - x)


def check(rows, t, rho):
    assert allowed(t, rho)
    c = {i: combine(i, 1, t) for i in STATIONS}
    r = {i: combine(i, 1, rho) / c[i] for i in STATIONS}
    gain2 = {i: 1 / (r[i] * c[i]) for i in STATIONS}
    values, surveys, masses = [], [], []
    for j, n in enumerate(rows):
        ell = (n[40] - t * n[19]) / (rho - t)
        k = (n[40] - rho * n[19]) / (2 * (rho - t))
        assert ell > 0 and k >= 0 and ell - 2 * k == n[19]
        # Realize this prediction with lambda=0 and D^2=ell.
        mass = k / ell
        masses.append(mass)
        assert 0 <= 2 * mass < min(r.values())
        lapse2 = {i: 1 - 2 * mass / r[i] for i in STATIONS}
        h2 = {i: lapse2[i] / r[i] ** 2 for i in STATIONS}
        d = {i: mass / (r[i] * lapse2[i]) for i in STATIONS}
        values.append(d)
        surveys.append(h2)
        for i in STATIONS:
            assert n[i] * gain2[i] == ell * lapse2[i]
            assert n[i] * d[i] == c[i] * k
            assert n[i] * (1 + 2 * d[i]) == combine(i, 1, rho) * ell
            assert h2[i] * (1 + 2 * d[i]) == 1 / r[i] ** 2
        if 0 < j < 10:
            u, v = d[19], d[40]
            assert from_pair(n, u, v) == (t, rho)
            if j == 3:
                assert (88 * u - 270 * v >= 91) == (t < 1)
                assert (40 * v - 66 * u >= 13) == (t > 1)
            if j == 5:
                assert 8 * max(u, v) - 18 * min(u, v) >= 5
                assert abs(u - v) > F(5, 8)
    chi = contrast(masses[3], masses[5], masses[7])
    assert chi == F(2, 13) * (1 + t) / (t - 1)
    assert F(2, 13) < abs(chi) < F(2, 5)
    for i in STATIONS:
        assert from_station(rows, i, values[3][i], values[7][i]) == (t, rho)
        assert contrast(*(surveys[j][i] for j in (3, 5, 7))) == chi
        ratio = F(rows[7][i], rows[3][i]) * surveys[3][i] / surveys[7][i]
        assert (ratio - 1) / (ratio + 1) == chi
    a = values[3][3] / values[3][8]
    assert a == (r[8] - 2 * masses[3]) / (r[3] - 2 * masses[3])
    assert values[3][40] / values[3][19] == (32 * a - 7) / 25
    assert chi == F(2, 13) * (48 * a + 17) / (48 * a - 38)
    return values


def sign_control(rows):
    # Two different vacuum descriptions with equal f values at all stations.
    x = F(1, 7)
    f19, f40 = F(6, 7), F(57, 56)
    assert 1 - x == f19 and F(3, 2) - x * F(3, 2) ** 3 == f40
    assert 3 * x * F(3, 2) ** 2 < 1
    rho = F(4, 9)
    t = rho * f19 / f40
    values = check(rows, t, rho)
    for j, n in enumerate(rows):
        h = t * n[19] / n[40]
        mass = (f19 - h * f40) / (2 * (1 - h))
        assert 0 <= mass < f19 / 2
        for i in STATIONS:
            f = f19 * combine(i, 1, rho) / combine(i, 1, t)
            assert f19 <= f <= f40
            assert mass / (f - 2 * mass) == values[j][i]
        if 0 < j < 10:
            assert mass / f40**2 > 0 > mass / F(3, 2) ** 2 - x * F(3, 2)


def main():
    rows = BEAR["books"]()
    for t, rho, pair in [
        (F(2, 9), F(4, 9), (F(91, 44), F(91, 270))),
        (F(9, 2), F(9, 4), (F(13, 66), F(13, 20))),
    ]:
        values = check(rows, t, rho)
        assert (values[3][19], values[3][40]) == pair
        print("312 pair", *(str(x) for x in pair), "predicts all 88 local ratios")
    for v in (F(1, 10), F(1, 10**6)):
        u = (5 + 18 * v) / 8
        assert u - v == F(5, 8) + F(5, 4) * v
        t, rho = from_pair(rows[5], u, v)
        assert rho == F(4, 9)
        balanced = check(rows, t, rho)[5]
        assert (balanced[19], balanced[40]) == (u, v)
    # Keep the same angle prediction and change the size of the tides.
    first = check(rows, F(2, 9), F(1, 3))
    second = check(rows, F(2, 9), F(4, 9))
    assert first[3][19] != second[3][19]
    assert first[3][40] / first[3][19] == second[3][40] / second[3][19]
    # Ratio-only and absolute tests can disagree.
    assert not allowed(*from_pair(rows[3], F(1, 2), F(1, 10)))
    assert F(1, 5) < F(44, 135)
    sign_control(rows)
    print(
        "Single-station inversion, bearings, contrast and opposite release signs passed"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()

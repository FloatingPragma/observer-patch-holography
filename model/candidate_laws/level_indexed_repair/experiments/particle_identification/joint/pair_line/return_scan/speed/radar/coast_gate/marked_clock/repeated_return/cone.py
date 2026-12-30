"""Check all pairwise exit angles, exact first-recoil ceilings and a rotating frame."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE / "bearings/read.py"))
X, J, D, R = (SURVEY[k] for k in ("X", "J", "D", "R"))


def cones():
    """Recover the D,R comparison as well as the two angles to the return."""
    measurements = SURVEY["load"](HERE / "bearings/books.json.gz")
    totals = {1: [], 2: []}
    for release in measurements.values():
        for panel in release["panels"].values():
            for r in totals:
                finite, exact = SURVEY["METER"]["responses"](panel["surveys"][str(r)])
                diagonal, cross = (F(5, 9), F(2, 9)) if r == 1 else (F(13, 21), F(4, 21))
                for u, v in combinations((J, D, R), 2):
                    for column in (finite, exact):
                        def d(i, j):
                            return column[i, i] + column[j, j] - column[i, j] - column[j, i]

                        a, b = d(X, u), d(X, v)
                        dot = (a + b - d(u, v))/2
                        assert a > 0 and b > 0 and dot > 0
                        if column is exact:
                            assert (a, b, dot) == (diagonal, diagonal, cross)
                        else:
                            totals[r].append(dot**2/(a*b))
    for r, limits in [(1, ("0.39859", "0.40094")), (2, ("0.30617", "0.30883"))]:
        assert len(totals[r]) == 8*7*3
        assert F(limits[0])**2 < min(totals[r]) <= max(totals[r]) < F(limits[1])**2
    return sum(map(len, totals.values()))


def below(ratio, count, limit):
    # Compare 2 h/(1+h²) with a rational endpoint by cross multiplication.
    a = pow(ratio.numerator - ratio.denominator, count-1)
    b = pow(ratio.numerator + ratio.denominator, count-1)
    assert 0 < a < b
    return 2*a*b*limit.denominator < (a*a + b*b)*limit.numerator


def ceilings(count):
    for mean, uncertainty, lo, hi in (
        ("206.7682827", "0.0000046", "4.8483e-52", "4.8484e-52"),
        ("3477.23", "0.23", "0.00170536", "0.00170537"),
        ("16.8170", "0.0011", "8.6008e-636", "8.6009e-636"),
    ):
        assert not below(F(mean), count, F(lo))
        assert below(F(mean), count, F(hi))
        assert below(F(mean) + 10*F(uncertainty), count, F("0.001714"))


def turning_chart():
    """An actual elastic sequence with fixed polar angles and changed azimuth."""
    m, c = 10, F(4, 13)
    k = 1 - c*c

    def unit(t):
        return (1 + t*t)/(1 - t*t), 2*t/(1 - t*t)

    def shell(target):
        energy, p, w = target  # transverse component is w times sqrt(k)
        return energy**2 - p*p - k*w*w

    def side(target, incident, outgoing, sign):
        energy, p, w = target
        e, s = unit(incident)
        f, q = unit(outgoing)
        return energy + e - f, p + s + c*q, w - sign*q

    e, s = unit(F(1, 100))
    speed = s/(m+e)
    energy = ((1+speed**2)*e - 2*speed*s)/(1-speed**2)
    recoil = (2*speed*e - (1+speed**2)*s)/(1-speed**2)
    first = m+e-energy, s-recoil, F(0)
    assert recoil < 0 and energy > 0 and energy**2 - recoil**2 == 1
    assert shell(first) == m*m
    # A root inside this interval gives an elastic second collision.
    lo, hi = [side(first, F(1, 3), F(j, 1000), 1) for j in (289, 293)]
    assert shell(lo) > m*m > shell(hi)
    # The second target coordinates are monotone in the outgoing parameter.
    # For any fixed third output the shell CHANGE is affine in these three
    # coordinates, so the eight box corners enclose the entire interval.
    for target in product(*zip(lo, hi, strict=True)):
        start = target[0] - target[1]
        assert 0 < start < F("9.10")
        a, b = [side(target, F(1, 10000), y, -1) for y in (0, F(1, 1000))]
        assert shell(a) < shell(target) < shell(b)
        assert b[0] - b[1] > F("9.07")
    assert (10-F("9.07"))/(10+F("9.07")) < F(11, 9)*(10-F("9.10"))/(10+F("9.10"))
    assert c*c - k < 0


def check():
    count = 3*SURVEY["load"](HERE / "lepton_comparison/books.json.gz")["cycles"]
    assert count == 12288
    ceilings(count)
    turning_chart()
    return cones()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "paid dot products checked against both corrected frames")

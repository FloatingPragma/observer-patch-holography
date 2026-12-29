"""Sharp lower bound on rest-mass multiplicity from paired positive stopping-work intervals."""

from fractions import Fraction as F
from itertools import combinations


def line(x, y):
    """Candidate rest energy as a function of reference rest energy."""
    x, y = F(x), F(y)
    if x <= 0 or y <= 0:
        raise ValueError("Both stopping works must be positive.")
    return y / x, (y * y - x * x) / (2 * x)


def value(coeff, ref):
    a, b = coeff
    return a * ref + b


def boxes(events):
    """Each row is (Xlo, Xhi, Ylo, Yhi); work uncertainties are independent boxes."""
    out = []
    for xl, xh, yl, yh in events:
        if not (0 < xl <= xh and 0 < yl <= yh):
            raise ValueError("Expected two ordered, strictly positive work intervals.")
        out.append((line(xh, yl), line(xl, yh)))
    if not out:
        raise ValueError("At least one event is needed.")
    return out


def mass_witness(bands, ref):
    """A minimum set of positive candidate masses meeting all bands at this reference."""
    intervals = sorted((value(hi, ref), value(lo, ref)) for lo, hi in bands)
    if intervals[0][0] <= 0:
        return None
    selected = []
    for hi, lo in intervals:
        if not selected or selected[-1] < lo:
            selected.append(hi)
    return selected


def minimum(events):
    """Return exact count, one positive reference mass and compatible candidate masses."""
    bands = boxes(events)
    lines = {part for band in bands for part in band} | {(F(0), F(0))}
    roots = {F(0)}
    for (a, b), (c, d) in combinations(lines, 2):
        if a != c and (r := (d - b) / (a - c)) > 0:
            roots.add(r)
    points = sorted(roots)
    trials = points[1:] + [(a + b) / 2 for a, b in zip(points, points[1:])]
    trials.append(points[-1] + 1)
    cases = []
    for r in trials:
        if (masses := mass_witness(bands, r)) is not None:
            cases.append((len(masses), r, tuple(masses)))
    return min(cases)


def exact(points, radius=F(0)):
    return [(x - radius, x + radius, y - radius, y + radius) for x, y in points]


def parent_line(x, y):
    """Independently established exclusive decay from one common parent at rest."""
    a, b = line(x, y)
    return a + 1, b + x + y


def parent_calibration(first, second):
    """Two positive stopping-work pairs; return (P,R) for a physical unique fit."""
    a, b = parent_line(*first)
    c, d = parent_line(*second)
    if a == c:
        raise ValueError("Parent lines are parallel or identical.")
    ref = (d - b) / (a - c)
    parent = a * ref + b
    if ref <= 0 or any(parent - ref <= x + y for x, y in (first, second)):
        raise ValueError("Intersection has a nonpositive rest energy.")
    return parent, ref


def held_mass(x, y, parent, ref):
    mass = parent - ref - x - y
    if mass <= 0 or mass != value(line(x, y), ref):
        raise ValueError(
            "Held stopping works are incompatible with the calibrated pair."
        )
    return mass


def main():
    three = [(1, 4), (2, 3), (3, 2)]
    framed = exact(three, F(1, 10))
    assert minimum(exact(three))[0] == minimum(framed)[0] == 3
    assert [value(line(x, y), 3) for x, y in three] == [F(39, 2), F(23, 4), F(7, 6)]
    one = [(F(5, 4), F(7, 4)), (F(8, 3), F(10, 3)), (F(33, 8), F(39, 8))]
    assert minimum(exact(one)) == (1, F(1), (F(2),))
    assert minimum(exact(one + one[:1])) == minimum(exact(one))
    assert minimum(exact([(1, 2), (2, 4)]))[0] == 2
    # Distinct point lines intersect at R=0 only.
    assert minimum(exact([(F(2, 3), F(4, 3)), (F(1, 4), F(3, 4))]))[0] == 2
    # Allow the intervals to touch in both works: the three rows can now represent two masses.
    assert minimum(exact(three, F(1, 2)))[0] == 2
    calibration = [(3, 3), (F(8, 5), F(12, 5))]
    parent, ref = parent_calibration(*calibration)
    assert (parent, ref) == (10, 2)
    y = F(7, 5)
    # The blinded first product must have M=6 from the independently read reference.
    assert (parent - ref) ** 2 - 2 * parent * y == 6**2
    assert parent - ref - y - 6 == F(3, 5)
    x = F(3, 5)
    sums = [a + b for a, b in [*calibration, (x, y)]]
    assert [sums[i] - sums[i + 1] for i in range(2)] == [2, 2]
    works = [*calibration, (x, y)]
    asym = [F(a - b) / (a + b) for a, b in works]
    assert [parent * v + parent - 2 * ref for v in asym] == sums
    assert all(ref - parent * v == m for v, m in zip(asym, (2, 4, 6), strict=True))
    assert (asym[1] - asym[2]) / (asym[0] - asym[1]) == 1
    e, mu, tau = map(F, ("0.51099895069", "105.6583755", "1776.93"))
    de, dm, dt = map(F, ("0.00000000016", "0.0000023", "0.09"))
    low = (tau - dt - mu - dm) / (mu + dm - e + de)
    high = (tau + dt - mu + dm) / (mu - dm - e - de)
    assert F("15.89370") < low < (tau - mu) / (mu - e) < high < F("15.89542")
    assert [held_mass(*row, parent, ref) for row in [*calibration, (x, y)]] == [2, 4, 6]
    for trial in [((1, 1), (1, 1)), ((3, 3), (3, 6))]:
        try:
            parent_calibration(*trial)
        except ValueError:
            pass
        else:
            raise AssertionError("Degenerate or inadmissible calibration was accepted.")
    try:
        held_mass(x, y + F(1, 10), parent, ref)
    except ValueError:
        pass
    else:
        raise AssertionError("Inconsistent held event was accepted.")
    print(
        "Common-parent example: P=10, R=2 from the first two. Held (3/5,7/5) gives M=6, ratios 1:2:3."
    )
    print(
        "Three opposed-order trials, also with ±1/10 work uncertainty: at least 3 masses."
    )
    print(
        "Three distinct positive work pairs on a common unknown reference: exactly 1 mass suffices at R=1, M=2."
    )
    print("With ±1/2 errors the first example permits two masses.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

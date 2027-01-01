"""Exact information matrices from first receipts, plus independent fixed-volume controls."""
from fractions import Fraction as F
from itertools import product
from math import asin, cos, isclose, log, pi, sin, sqrt
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("read.py")))
KEYS = (0, 5, 3, 25)
MASKS = {"coarse": ((0, 1, 2, 3),), "one": ((0,), (1, 2, 3)),
         "joint": ((0,), (1,), (2, 3))}


def classes(records, caller, readers, coarse=False):
    bins = {}
    for kept, i in product((True, False), range(4)):
        row = records[caller, "original" if kept else "parked", KEYS[i]]
        key = tuple(row[h] for h in readers)
        if coarse and not kept:
            key = None
        bins.setdefault(key, []).append((kept, i))
    return list(bins.values())


def form(partition, q, p):
    """Evaluate the Fisher matrix and the source derivative of Shannon entropy."""
    matrix = [[F(0)]*3 for _ in range(3)]
    slope = 0
    for group in partition:
        prob = sum((q if a else 1-q)*p[i] for a, i in group)
        dp = [sum((q if a else 1-q)*((i == j)-(i == 3)) for a, i in group)
              for j in range(3)]
        dq = sum((1 if a else -1)*p[i] for a, i in group)
        slope -= dq*log(prob)
        for i, j in product(range(3), repeat=2):
            matrix[i][j] += dp[i]*dp[j]/prob
    return matrix, slope


def det(m):
    return sum(m[0][j]*(m[1][(j+1)%3]*m[2][(j+2)%3]-m[1][(j+2)%3]*m[2][(j+1)%3])
               for j in range(3))


def common_answers(records, callers, readers):
    """Finest question on the 12 settings answerable by each named reader.

    The question must be unchanged across callers. The decoder can know the
    caller. Merge any settings confused by one reader, then take the closure.
    """
    settings = list(product(("original", "replaced", "parked"), KEYS))
    block = {x: frozenset([x]) for x in settings}
    for caller, h in product(callers, readers):
        first = {}
        for x in settings:
            word = records[(caller, *x)][h]
            y = first.setdefault(word, x)
            merged = block[x] | block[y]
            for z in merged:
                block[z] = merged
    return set(block.values())


def check_common(records):
    protocols = (7, 52, 16, 18, 33, 35, 79)
    homes = R["HOMES"]
    paid = {frozenset((arm, i) for arm in ("original", "replaced")) for i in KEYS}

    def withdrawn(*groups):
        return {frozenset(("parked", i) for i in group) for group in groups}

    for caller in protocols:
        alone = 0 if caller in (7, 18) else 5
        others = set(KEYS)-{alone}
        assert common_answers(records, [caller], homes) == paid | withdrawn([alone], others)
        # Direct translation and both legs of the indirect translation must
        # be functions of the available word on every setting.
        maps = {edge: {} for edge in ((14, 31), (31, 46), (14, 46))}
        for (c, arm, i), row in records.items():
            if c != caller:
                continue
            for (a, b), table in maps.items():
                assert table.setdefault(row[a], row[b]) == row[b]
        ab, bc, ac = maps.values()
        assert len(ab) == len(ac) == 7 and len(bc) == 6
        assert {x: bc[ab[x]] for x in ab} == ac
        assert len(set(ac.values())) == 6  # No inverse back to all seven.
    assert common_answers(records, protocols, homes) == paid | withdrawn(KEYS)
    assert common_answers(records, protocols, [14]) == paid | withdrawn([0], [5], [3, 25])
    assert len(common_answers(records, (*protocols, 0), homes)) < 5
    print("Seven direct and indirect translations agree. Six common classes at fixed closure, five across closures.")


def check_matrix(records):
    for caller in (7, 52, 16, 18, 33, 35, 79):
        for names, kind in (((31,), "coarse"), ((31,), "one"), ((46,), "one"),
                            ((31, 46), "one"), ((14,), "joint"), ((14, 31, 46), "joint")):
            partition = classes(records, caller, names, kind == "coarse")
            groups = MASKS[kind]
            if caller not in (7, 18) and kind == "one":
                groups = ((1,), (0, 2, 3))
            expected = [[(True, i)] for i in range(4)]+[[(False, i) for i in g] for g in groups]
            assert sorted(partition) == sorted(expected)
            for q in (F(1, 5), F(2, 3), F(5, 6)):
                for counts in ((1, 1, 1, 1), (2, 3, 5, 7), (8, 1, 3, 4)):
                    p = [F(n, sum(counts)) for n in counts]
                    g, slope = form(partition, q, p)
                    midpoint, _ = form(partition, F(1, 2), p)
                    baseline = [[(F(1, 1)/p[i] if i == j else 0)+1/p[3]
                                 for j in range(3)] for i in range(3)]
                    assert det(g)/det(baseline) == q**(4-len(groups))
                    # The retained Fisher matrix and the pooled one give an
                    # orthogonal projection in whitened coordinates.
                    proj = [[(g[i][j]-q*baseline[i][j])/(1-q) for j in range(3)]
                            for i in range(3)]
                    inverse = [[(p[i] if i == j else 0)-p[i]*p[j] for j in range(3)]
                               for i in range(3)]
                    for i, j in product(range(3), repeat=2):
                        assert sum(proj[i][a]*inverse[a][b]*proj[b][j]
                                   for a,b in product(range(3), repeat=2)) == proj[i][j]
                        assert 2*midpoint[i][j] == baseline[i][j]+proj[i][j]
                    if q == F(2, 3) and counts == (1, 1, 1, 1):
                        target = dict(coarse=log(2), one=0.75*log(3)-log(2), joint=-log(2)/2)
                        assert isclose(slope, target[kind], abs_tol=1e-13)
                        # Keep the price probabilities fixed. Move weight from 3 to 0.
                        change = 0
                        for group in partition:
                            prob = sum((q if a else 1-q)*p[i] for a, i in group)
                            rate = sum((q if a else 1-q)*((i == 0)-(i == 2)) for a, i in group)
                            change -= rate*log(prob)
                        one = log(3)/3 if caller in (7, 18) else 0
                        expected = dict(coarse=0, one=one, joint=log(2)/3)
                        assert isclose(change, expected[kind], abs_tol=1e-13)
    assert classes(records, 0, (14, 31, 46))[0] == [(True, 0), (False, 3)]
    print("Seven closures. Full records, regional projections and all three entropy slopes pass.")


def cap(radius, distance):
    x = distance/radius
    return (2*pi*radius**3*(x-sin(x)*cos(x)), 4*pi*radius**2*sin(x)**2)


def fixed_area(radius, volume):
    lo, hi = 0, 0.4*radius
    assert cap(radius, hi)[0] > volume
    for _ in range(60):
        mid = (lo+hi)/2
        if cap(radius, mid)[0] < volume:
            lo = mid
        else:
            hi = mid
    return cap(radius, hi)[1]


def check_volume():
    # L=1. The three survey radii are deliberately small and interior.
    q = 2/3
    for x in (0.04, 0.09, 0.16):
        r = 2*sqrt(q)
        volume, area = cap(r, r*x)
        step = 1e-5
        low, high = [fixed_area(2*sqrt(q+delta), volume) for delta in (-step, step)]
        predicted = 16*pi*(sin(x)**2-1.5*cos(x)/sin(x)*(x-sin(x)*cos(x)))
        assert low < area < high
        assert isclose((high-low)/(2*step), predicted, rel_tol=2e-5)
        assert area < fixed_area(2, volume)
    # One reader. Compute curvature both from the warping function and from the report split.
    for angle in (pi/3, pi/4):
        for q in (0.2, 2/3, 0.8):
            a = 2
            radius = a*sqrt(q)*sin(angle)
            first, second = sqrt(q)*cos(angle), -radius/a**2
            scalar = 2*((1-first**2)/radius**2 - 2*second/radius)
            assert isclose(scalar, (6+2*(1/q-1)/sin(angle)**2)/a**2)
    print("Round fixed volumes and the single-reader curvature control pass.")


def check():
    records = R["check"]()
    check_common(records)
    check_matrix(records)
    check_volume()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

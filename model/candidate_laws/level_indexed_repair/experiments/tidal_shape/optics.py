"""Exact observer comparisons on the 20-dimensional algebraic curvature space."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

BASE = run_path(str(Path(__file__).with_name("replay.py")))
E, O, add, scale, metric = (BASE[k] for k in ("E", "O", "plus", "scale", "metric"))
FRAMES = [O, *BASE["frames"]()]
PLANES = list(combinations(range(4), 2))
PAIRS = list(combinations_with_replacement(range(6), 2))
# Symmetric curvature operator. First Bianchi eliminates (03,12).
COLUMNS = [p for p in PAIRS if p != (2, 3)]
VACUUM = [
    Q(metric(E[i], E[i]) * metric(E[j], E[j])) if m == n else Q(0)
    for m, n in COLUMNS
    for i, j in [PLANES[m]]
]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def wedge(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i, j in PLANES]


def tide(u, a, b):
    """Linear functional -R(u,a,u,b), expressed in the 20 free entries."""
    p, q = wedge(u, a), wedge(u, b)
    c = {(i, j): -p[i] * q[j] - (p[j] * q[i] if i != j else 0) for i, j in PAIRS}
    c[0, 5] -= c[2, 3]
    c[1, 4] += c[2, 3]
    return tuple(c[k] for k in COLUMNS)


def axes(u):
    # Standard boost with the spatial axes carried without an extra turn.
    v = add(u, O)
    xyz = [add(E[j], scale(u[j] / (1 + u[0]), v)) for j in range(1, 4)]
    assert metric(u, u) == -1 and all(metric(a, a) == 1 for a in xyz)
    assert all(metric(a, b) == 0 for a, b in combinations([u, *xyz], 2))
    return xyz


def difference(u, a, b, ref):
    return add(tide(u, a, b), scale(-1, tide(u, ref, ref)))


def shape(u):
    a, b, c = axes(u)
    return [
        difference(u, a, a, c),
        difference(u, b, b, c),
        tide(u, a, b),
        tide(u, a, c),
        tide(u, b, c),
    ]


def pilot_readings(u):
    """Two transverse differences and the mixed component, in local phase units."""
    a, b, c = axes(u)
    return [
        scale(1 / (u[0] - u[1]) ** 2, v)
        for v in (difference(u, b, b, a), difference(u, c, c, a), tide(u, b, c))
    ]


def predict(rows, coeffs):
    return [
        tuple(dot(col, coeffs) for col in zip(*items, strict=True))
        for items in zip(*rows, strict=True)
    ]


def optical():
    # O, moving along the forward ray, moving against it.
    rows = [pilot_readings(u) for u in FRAMES[:3]]
    for sign in (1, -1):
        k = add(O, scale(sign, E[1]))
        direct = [tide(k, E[i], E[j]) for i, j in ((2, 2), (3, 3), (2, 3))]
        weights = (
            [Q(-90, 160), Q(9, 160), Q(81, 160)]
            if sign == 1
            else [Q(-90, 160), Q(1, 160), Q(729, 160)]
        )
        assert sum(map(abs, weights)) == (Q(9, 8) if sign == 1 else Q(41, 8))
        assert predict(rows, weights) == direct
        assert all(dot(row, VACUUM) == 0 for row in direct)
        # Unaligned transverse axes still allow the trace comparison.
        trace = add(*direct[:2])
        assert trace == tuple(
            sum(s * tide(k, d, d)[j] for s, d in zip((-1, 1, 1, 1), E))
            for j in range(20)
        )
    # Withhold an observer with relative speed 3/5 and x=4.
    fourth = add(scale(Q(5, 4), O), scale(Q(3, 4), E[1]))
    knots = [Q(1), Q(9), Q(1, 9)]
    weights = []
    for i, x in enumerate(knots):
        y, z = [p for j, p in enumerate(knots) if j != i]
        weights.append((4 - y) * (4 - z) / ((x - y) * (x - z)))
    assert weights == [Q(175, 64), Q(21, 128), Q(-243, 128)]
    assert predict(rows, weights) == pilot_readings(fourth)
    print("Fourth observer coefficients", *(str(x) for x in weights))


def pivot_rows(rows):
    """Select independent comparisons by exact row elimination."""
    basis = {}
    used = []
    for index, row in enumerate(rows):
        v = row
        for j, b in basis.items():
            if v[j]:
                v = add(v, scale(-v[j], b))
        if any(v):
            j = next(j for j, x in enumerate(v) if x)
            basis[j] = scale(1 / v[j], v)
            used.append(index)
    return used


def check():
    optical()
    # Each entry here has already been converted to O's reference
    # frequency and oriented axes by the measured frame translations.
    systems = [shape(u) for u in FRAMES]
    ids = (0, 1, 3, 5, 7)
    rows = sum((systems[i] for i in ids), [])
    used = pivot_rows(rows)
    assert used == [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 14, 15, 16, 17, 20, 23]
    # Fix the remaining scalar representative by R_0101=0. Forecast
    # all entries of all frames as linear combinations of the 19 readings.
    assert VACUUM[0] == -1
    training = [rows[i] for i in used]
    all_rows = sum(systems, [])
    assert all(dot(row, VACUUM) == 0 for row in all_rows)
    five = run_path(str(Path(__file__).with_name("five.py")))
    tr, solve, mul = five["tr"], five["solve"], five["mul"]
    transposed = tr(training)[1:]
    weights = tr(solve(transposed, tr(all_rows)[1:]))
    assert mul(weights, training) == [list(row) for row in all_rows]
    held = [weights[5 * i + j] for i in range(10) if i not in ids for j in range(5)]
    worst = max(sum(map(abs, w)) for w in held)
    assert worst == Q(459, 8)
    print("Five frames rank 19. Held 25 comparisons. Sharp error factor", worst)
    # All five fitted frames distinguish unequal scalar-free responses.
    # The first four still have unresolved directions.
    assert len(pivot_rows(rows[:20])) == 17


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

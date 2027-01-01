"""One prompt phase echo fixes the range unit up to a constant.

All checks use constructed range derivatives at a single observer.
"""

from fractions import Fraction as Q
from itertools import product, permutations
from pathlib import Path
from runpy import run_path

FIVE = run_path(str(Path(__file__).with_name("five.py")))
I, mul, tr, lin, solve = (FIVE[k] for k in ("I", "mul", "tr", "lin", "solve"))


def rates(data, spin=None):
    """Phase derivatives of log angular frequency for an echo-scaled survey."""
    (g, h), (dg, dh), (gg, hh), (ggg, hhh) = FIVE["grams"](data, 3)
    FIVE["positive"](g)
    c = solve(g, h)
    v = solve(g, lin((1, dh), (-1, mul(dg, c))))
    a = solve(g, lin((1, hh), (-1, mul(gg, c)), (-2, mul(dg, v))))
    j = solve(g, lin((1, hhh), (-1, mul(ggg, c)), (-3, mul(gg, v)), (-3, mul(dg, a))))
    b = lin((1, mul(g, a)), (1, mul(dg, v)))
    db = lin((1, mul(g, j)), (2, mul(dg, a)), (1, mul(gg, v)))

    def diag(x, y):
        return [row[i] for i, row in enumerate(mul(tr(x), y))]

    gv = mul(g, v)
    q = diag(v, gv)
    aq = diag(a, gv)
    numerator = diag(v, b)
    db1, db2 = diag(a, b), diag(v, db)
    result = []
    for i, d in enumerate(q):
        if d:
            rho = numerator[i] / d
            slope = (db1[i] + db2[i] - rho * (numerator[i] + aq[i])) / d
            result.append((rho, slope))
    if not result or len(set(result)) != 1:
        raise ValueError("No common local rate")
    if len(result) == 2:
        predicted = lin(
            (1, mul(tr(hhh), c)),
            (3, mul(tr(hh), v)),
            (3, mul(tr(dh), a)),
            (1, mul(tr(h), j)),
        )
        if any(data[0, 4 + i][3] != predicted[i][i] for i in range(2)):
            raise ValueError("Extra height at third order")
    if spin is not None:
        # Differentiate (2S - rho G)V = -b, using S' = rho S.
        rho, slope = result[0]
        s = mul(g, spin)
        m = lin((2, s), (-rho, g))
        dm = lin((2 * rho, s), (-slope, g), (-rho, dg))
        residual = lin((1, mul(dm, v)), (1, mul(m, a)), (1, db))
        if any(any(row) for row in residual):
            raise ValueError("Inconsistent spin")
    return result[0]


def read(data):
    raw, alpha, spin, prediction = FIVE["fit"](data)
    rho, slope = rates(data, spin)
    if rho != -2 * alpha:
        raise ValueError("Inconsistent clock")
    return rho, slope, lin((1, raw), (-slope, I)), prediction


def synthetic(p, v, k, f, df, ddf, bias=0, tilt=0):
    # Differentiate y=f p on O's proper clock, then change to phase.
    # The third derivative of f and first derivative of k are arbitrary.
    a = mul(k, p)
    j = lin((1, mul(k, v)), (1, p))
    y = lin((f, p))
    dy = lin((df / f, p), (1, v))
    ddy = lin((ddf / f**2, p), (2 * df / f**2, v), (1 / f, a), (-df / f**2, dy))
    dddy = lin(
        (Q(2) / f**3, p),
        (3 * ddf / f**3, v),
        (3 * df / f**3, a),
        (1 / f**2, j),
        (-ddf / f**3, dy),
        (-3 * df / f**2, ddy),
    )
    # h=exp(tilt * phase + bias * phase^2/2), evaluated at phase 0.
    ss = tilt**2 + bias
    dddy = lin((1, dddy), (3 * tilt, ddy), (3 * ss, dy), (tilt**3 + 3 * tilt * bias, y))
    ddy = lin((1, ddy), (2 * tilt, dy), (ss, y))
    dy = lin((1, dy), (tilt, y))
    data = FIVE["measurements"]([y, dy, ddy])
    for (i, l), row in data.items():
        u, t, z, w = [
            [r[l - 1] - (r[i - 1] if i else 0) for r in m] for m in (y, dy, ddy, dddy)
        ]
        row.append(
            2 * sum(x * b + 3 * c * d for x, b, c, d in zip(u, w, t, z, strict=True))
        )
    return data


def tours():
    """Recover one local scale from two phase paths, withhold four."""
    lengths = {
        (0, 1): 44,
        (0, 2): 117,
        (0, 3): 240,
        (1, 2): 125,
        (1, 3): 244,
        (2, 3): 267,
    }
    for a, b in ((1, 2), (1, 3), (2, 3)):
        assert lengths[a, b] ** 2 == lengths[0, a] ** 2 + lengths[0, b] ** 2
    paths = list(permutations((1, 2, 3)))

    def length(path):
        return sum(
            lengths[tuple(sorted((i, j)))]
            for i, j in zip((0,) + path, path + (0,), strict=True)
        )

    sides = list(map(length, paths))
    assert sides == [676, 672, 726, 672, 726, 676]
    for f, g, h in product((Q(1), Q(7, 5)), repeat=3):
        for waits in product((Q(0), Q(1), Q(15, 2)), repeat=3):
            # h=1 for common station waits. h>1 adds an edge-length cost.
            phases = [
                f * h * length(path) + sum(waits[i - 1] for i in path) for path in paths
            ]
            measured = [g * l for l in sides]
            ratio = (phases[2] - phases[0]) / (measured[2] - measured[0])
            assert ratio == f * h / g
            for j in (1, 3, 4, 5):
                assert phases[j] == phases[0] + ratio * (measured[j] - measured[0])
            # A change specific to one turn can be observed on the third tour.
            assert phases[1] + 1 != phases[0] + ratio * (measured[1] - measured[0])
    print("108 station-delay and 108 length-dependent controls. Four held tours each.")


def line():
    # Flat relative dynamics. Proper separations 1+t and 3+2t.
    # O's pilot phase is t+t^2/2. No tip crosses O.
    def reading(t):
        f = 1 + t
        a, b = 1 + t, 3 + 2 * t
        return f * a, f * b, (a + f) / f, (b + 2 * f) / f

    def estimate(row):
        a, b, da, db = row
        return abs(a * db - b * da)

    marks = [Q(0), Q(1, 4), Q(1), Q(3)]
    assert [estimate(reading(t)) for t in marks] == [1 + t for t in marks]
    # A common drifting wait multiplies W by h^2 even when h' is nonzero.
    for t in marks:
        a, b, da, db = reading(t)
        h, dh = 1 + t * t, 2 * t / (1 + t)
        assert estimate((h * a, h * b, h * da + dh * a, h * db + dh * b)) == h * h * (
            1 + t
        )
    # Tilt the two directions between the alignment marks 0 and 1.
    # y=t(1-t)(1+t-t^2) solves y''=-12y/(1+t-t^2).
    for t in (Q(0), Q(1, 3), Q(2, 3), Q(1)):
        y = t - 2 * t**3 + t**4
        dy = 1 - 6 * t**2 + 4 * t**3
        assert -12 * t + 12 * t * t == -12 * y / (1 + t - t * t)
        a, b = (1 + t, y), (3 + 2 * t, -y)
        va, vb = (1, dy), (2, -dy)
        assert sum(x * w - z * u for x, z, u, w in zip(a, b, va, vb, strict=True)) == -1
        assert (a[0] * b[1] == a[1] * b[0]) == (t in (0, 1))
    # A co-expanding pair has zero Wronskian.
    assert estimate((1, 2, 3, 6)) == 0


def check():
    line()
    tours()
    p = [[2, 1, -1, 3, 1], [0, 3, 2, 4, -1], [0, 0, 1, 2, 5]]
    v = [[1, -2, 4, 2, 1], [3, 2, 0, 5, -3], [1, 0, 2, 1, 0]]
    basis = [r[:3] for r in p]
    for x, y, f, df, ddf in product((Q(1), Q(3, 2)), repeat=5):
        k = [[x, 2, -1], [2, y, 4], [-1, 4, x - y]]
        target = solve(basis, mul(lin((1 / f**2, k)), basis))
        for bias, tilt in ((0, 0), (2, 0), (0, 1), (2, 1)):
            d = synthetic(p, v, k, f, df, ddf, bias, tilt)
            held = d.pop((4, 5))
            rho, slope, total, pred = read(d)
            assert pred == held[:3]
            assert rho == df / f**2 + 2 * tilt
            assert slope == ddf / f**3 - 2 * df**2 / f**4 + 2 * bias
            assert total == lin((1, target), (-bias - df * tilt / f**2 - tilt**2, I))
            # A single moving extra tip already fixes the rate.
            solo = {key: w for key, w in d.items() if 5 not in key}
            # Use the same tip twice to expose the one-column case.
            for i in range(4):
                solo[i, 5] = solo[i, 4]
            assert rates(solo) == (rho, slope)
            # A constant round trip multiplier changes no answer.
            assert read({key: [9 * t for t in w] for key, w in d.items()})[:3] == (
                rho,
                slope,
                total,
            )
    # Change just the third derivative at tip 4.
    d[1, 4][3] += 1
    try:
        read(d)
    except ValueError as err:
        assert str(err) == "No common local rate"
    else:
        raise AssertionError("Missed unequal phase corrections")
    print(
        "32 local clocks, 96 varying waits, fixed gains and disagreement control pass."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

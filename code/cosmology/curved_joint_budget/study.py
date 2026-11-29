"""Certified free-ruler cone exclusions for curved FLRW source budgets."""

import argparse
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from hashlib import sha256
import itertools
import json
from math import sqrt
from pathlib import Path
import time

import numpy as np
from scipy.optimize import linprog
from scipy.stats import chi2, norm

from cosmology.paid_trail_bao import astronomical_budget as prior

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "paid_trail_bao"
PREFIX = "desi_gaussian_bao_ALL_GCcomb_"
QMAX = F(25)
AGE_K = Decimal("2.65")
BARYON, NEUTRINO, RADIATION = F(".02383"), F(".003"), F(".00005")
PANELS = 64
UNIT = 2.0**-53


def edges(mean, variance, k):
    with localcontext() as ctx:
        ctx.prec = 70
        d, v = Decimal(mean), Decimal(variance)
        width = k * v.sqrt()
        step = Decimal(".000000000001")
        return (
            F((d - width).quantize(step, rounding=ROUND_FLOOR)),
            F((d + width).quantize(step, rounding=ROUND_CEILING)),
        )


def decimal_exact(value):
    with localcontext() as ctx:
        ctx.prec = 200
        result = Decimal(value.numerator) / Decimal(value.denominator)
    assert F(result) == value
    return str(result)


def load():
    means = [
        line.split()
        for line in (DATA / (PREFIX + "mean.txt")).read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]
    cov = [
        [F(x) for x in line.split()]
        for line in (DATA / (PREFIX + "cov.txt")).read_text().splitlines()
    ]
    assert len(means) == len(cov) == 13 and all(len(row) == 13 for row in cov)
    y = [F(row[1]) for row in means]
    c = np.array(cov, float)
    cf = np.linalg.inv(c)
    # Exact rational LDL pivots certify covariance positive definiteness.
    ll = [[F(int(i == j)) for j in range(13)] for i in range(13)]
    dd = []
    for i in range(13):
        d = cov[i][i] - sum(ll[i][j] ** 2 * dd[j] for j in range(i))
        assert d > 0
        dd.append(d)
        for j in range(i + 1, 13):
            assert cov[i][j] == cov[j][i]
            ll[j][i] = (
                cov[j][i] - sum(ll[j][k] * ll[i][k] * dd[k] for k in range(i))
            ) / d
    return means, y, cov, cf


MEANS, Y, COV, INV = load()
ZF = np.array([float(row[0]) for row in MEANS])
KINDS = [row[2] for row in MEANS]
YF = np.array(Y, float)


def shape(z):
    x = 1 + z
    return (x**3 - 1, x**2 - 1, x**4 - 1)


def rows(cap):
    result = []
    radial = []
    for i, row in enumerate(MEANS):
        if row[2] == "DH_over_rs":
            lo, hi = edges(row[1], decimal_exact(COV[i][i]), Decimal(5))
            radial.append((F(row[0]), lo, hi))
    clocks = []
    for z, mean, stat, syst in prior.CLOCKS:
        lo, hi = edges(mean, str(Decimal(stat) ** 2 + Decimal(syst) ** 2), AGE_K)
        clocks.append((F(z), (lo / 100) ** 2, (hi / 100) ** 2))

    def add(a, b, label):
        result.append((tuple(a), b, label))

    for i, (zi, li, _) in enumerate(radial):
        for j, (zj, _, uj) in enumerate(radial):
            add(
                [
                    li**2 * a - uj**2 * b
                    for a, b in zip(shape(zi), shape(zj), strict=True)
                ],
                uj**2 - li**2,
                f"radial {i}/{j}",
            )
    for i, (zi, li, _) in enumerate(clocks):
        for j, (zj, _, uj) in enumerate(clocks):
            add(
                [li * a - uj * b for a, b in zip(shape(zj), shape(zi), strict=True)],
                uj - li,
                f"age ratio {i}/{j}",
            )
    maximum = (1 + cap) * BARYON + NEUTRINO
    for i, (z, lo, _) in enumerate(clocks):
        a = shape(z)
        add(
            [lo * int(j == 0) - maximum * a[j] for j in range(3)],
            maximum,
            f"matter cap at age {i}",
        )
        add(
            [lo * int(j == 2) - RADIATION * a[j] for j in range(3)],
            RADIATION,
            f"radiation cap at age {i}",
        )
    add([1, 1, 1], F(1), "vacuum nonnegative")
    add([-1, 0, 0], F(0), "matter nonnegative")
    add([0, 0, -1], F(0), "radiation nonnegative")
    lower_h2 = max(
        lo / (1 + z) ** 2 - maximum * z - RADIATION * ((1 + z) ** 2 - 1)
        for z, lo, _ in clocks
    )
    assert lower_h2 > 0
    return result, lower_h2, maximum


def solve(a, b):
    a = [[F(x) for x in row] + [F(v)] for row, v in zip(a, b, strict=True)]
    for i in range(len(a)):
        p = next(j for j in range(i, len(a)) if a[j][i])
        a[i], a[p] = a[p], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(len(a)):
            if j != i:
                a[j] = [x - a[j][i] * y for x, y in zip(a[j], a[i], strict=True)]
    return [row[-1] for row in a]


def curvature_certificate(ineq):
    a = np.array([row[0] for row in ineq], float)
    b = np.array([row[1] for row in ineq], float)
    fit = linprog([0, 1, 0], A_ub=a, b_ub=b, bounds=[(None, None)] * 3, method="highs")
    assert fit.success
    support = np.flatnonzero(abs(fit.ineqlin.marginals) > 1e-9).tolist()
    for chosen in itertools.combinations(support, 3):
        try:
            weights = solve(
                [[ineq[i][0][j] for i in chosen] for j in range(3)], [0, 1, 0]
            )
        except (StopIteration, ZeroDivisionError):
            continue
        if all(w <= 0 for w in weights):
            value = sum(w * ineq[i][1] for i, w in zip(chosen, weights, strict=True))
            if value > 0:
                return {str(i): str(w) for i, w in zip(chosen, weights, strict=True)}
    raise ArithmeticError("No positive-curvature dual certificate found")


def check_curvature(ineq, certificate):
    pairs = [(int(i), F(w)) for i, w in certificate.items()]
    assert all(w <= 0 for _, w in pairs)
    assert [sum(w * ineq[i][0][j] for i, w in pairs) for j in range(3)] == [0, 1, 0]
    bound = sum(w * ineq[i][1] for i, w in pairs)
    assert bound > 0
    return bound


def down(x):
    return np.nextafter(x, -np.inf)


def up(x):
    return np.nextafter(x, np.inf)


def add(x, y, upper):
    return up(x + y) if upper else down(x + y)


def mul(x, y, upper):
    return up(x * y) if upper else down(x * y)


def div(x, y, upper):
    return up(x / y) if upper else down(x / y)


def power(x, n, upper):
    result = np.ones_like(x)
    for _ in range(n):
        result = mul(result, x, upper)
    return result


def positive_sum(x, upper):
    gamma = up(x.shape[-1] * UNIT / (1 - x.shape[-1] * UNIT))
    total = x.sum(axis=-1)
    factor = down(1 - gamma)
    return div(total, factor, True) if upper else mul(total, factor, False)


def polynomial(theta, t, upper):
    x = add(1, t, upper)
    x2 = mul(x, x, upper)
    x3 = mul(x2, x, upper)
    x4 = mul(x2, x2, upper)
    coeff = [np.maximum(0, add(q, -1, upper)) for q in (x3, x2, x4)]
    out = np.ones_like(t)
    for a, q in zip(theta, coeff, strict=True):
        out = add(out, mul(a, q, upper), upper)
    return out


def curve_values(theta, t, upper):
    # Reciprocal-square-root reverses the polynomial bound.
    p = polynomial(theta, t, not upper)
    root = down(np.sqrt(p)) if upper else up(np.sqrt(p))
    return div(1, root, upper)


def fourth_bound(low, high, left, right):
    x = up(1 + right)
    pp = polynomial(low, left, False)
    inv = up(1 / down(np.sqrt(pp)))
    m, k, r = high
    p1 = add(
        add(
            mul(mul(3, m, True), power(x, 2, True), True),
            mul(mul(2, k, True), x, True),
            True,
        ),
        mul(mul(4, r, True), power(x, 3, True), True),
        True,
    )
    p2 = add(
        add(mul(mul(6, m, True), x, True), mul(2, k, True), True),
        mul(mul(12, r, True), power(x, 2, True), True),
        True,
    )
    p3 = add(mul(6, m, True), mul(mul(24, r, True), x, True), True)
    p4 = mul(24, r, True) * np.ones_like(x)
    terms = [
        mul(mul(105 / 16, power(p1, 4, True), True), power(inv, 9, True), True),
        mul(
            mul(mul(45 / 4, power(p1, 2, True), True), p2, True),
            power(inv, 7, True),
            True,
        ),
        mul(mul(9 / 4, power(p2, 2, True), True), power(inv, 5, True), True),
        mul(mul(mul(3, p1, True), p3, True), power(inv, 5, True), True),
        mul(mul(0.5, p4, True), power(inv, 3, True), True),
    ]
    result = terms[0]
    for term in terms[1:]:
        result = add(result, term, True)
    return result


def integral(low, high):
    zlo, zhi = down(ZF), up(ZF)
    grid = np.arange(2 * PANELS + 1) / (2 * PANELS)
    tlo = down(zlo[:, None] * grid)
    thi = up(zhi[:, None] * grid)
    # At t=0 the exact value is1; intersecting with t>=0 is mathematical domain information.
    tlo = np.maximum(tlo, 0)
    flo = curve_values(high, thi, False)
    fhi = curve_values(low, tlo, True)
    weights = np.tile([2.0, 4.0], PANELS + 1)[: 2 * PANELS + 1]
    weights[[0, -1]] = 1
    slo = div(
        mul(zlo, positive_sum(mul(flo, weights, False), False), False),
        6 * PANELS,
        False,
    )
    shi = div(
        mul(zhi, positive_sum(mul(fhi, weights, True), True), True), 6 * PANELS, True
    )
    left = tlo[:, ::2][:, :-1]
    right = thi[:, ::2][:, 1:]
    derivative = fourth_bound(low, high, left, right)
    step = up(zhi / PANELS)
    error = mul(
        div(power(step, 5, True), 2880, True), positive_sum(derivative, True), True
    )
    return np.maximum(0, down(slo - error)), up(shi + error)


def curvature_distance(k, i, upper):
    w = mul(k, mul(i, i, upper), upper)
    term = i.copy()
    out = i.copy()
    for j in range(1, 13):
        term = div(mul(term, w, upper), (2 * j) * (2 * j + 1), upper)
        out = add(out, term, upper)
    if upper:
        first = div(mul(term, w, True), 26 * 27, True)
        ratio = div(w, 28 * 29, True)
        assert max(ratio) < 1
        out = add(out, div(first, down(1 - ratio), True), True)
    return out


def cube_root(x, upper):
    candidate = float(np.cbrt(x))
    target = F(float(x))
    while F(candidate) ** 3 < target if upper else F(candidate) ** 3 > target:
        candidate = float(up(candidate) if upper else down(candidate))
    return candidate


def distances(low, high):
    il, iu = integral(low, high)
    dl = curvature_distance(low[1], il, False)
    du = curvature_distance(high[1], iu, True)
    hl = curve_values(high, up(ZF), False)
    hu = curve_values(low, down(ZF), True)
    lower = []
    upper = []
    for i, kind in enumerate(KINDS):
        if kind == "DM_over_rs":
            a, b = dl[i], du[i]
        elif kind == "DH_over_rs":
            a, b = hl[i], hu[i]
        else:
            a = cube_root(
                mul(mul(down(ZF[i]), mul(dl[i], dl[i], False), False), hl[i], False),
                False,
            )
            b = cube_root(
                mul(mul(up(ZF[i]), mul(du[i], du[i], True), True), hu[i], True), True
            )
        lower.append(float(a))
        upper.append(float(b))
    return np.array(lower), np.array(upper)


def exact_ellipsoid(weights):
    center = sum(F(w) * y for w, y in zip(weights, Y, strict=True))
    variance = sum(
        F(weights[i]) * COV[i][j] * weights[j] for i in range(13) for j in range(13)
    )
    return center > 0 and variance >= 0 and center**2 > QMAX * variance


def exact_cone(weights, lo, hi):
    return (
        sum(
            F(w) * F(float(b if w >= 0 else a))
            for w, a, b in zip(weights, lo, hi, strict=True)
        )
        <= 0
    )


def separator(lo, hi):
    center = (lo + hi) / 2
    error = (hi - lo) / 2
    w0 = INV @ YF
    w1 = INV @ center
    den = w1 @ center - abs(w1) @ error
    if den <= 0:
        return None
    left = (w0 @ center) / (w1 @ center)
    right = (w0 @ center + abs(w0) @ error) / den
    # The exact interval support of w0-t*w1 is monotone in t on this box.
    # Finding its root avoids the cancellation lost by separate norm bounds.
    for _ in range(30):
        mid = (left + right) / 2
        test = w0 - mid * w1
        if test @ center + abs(test) @ error > 0:
            left = mid
        else:
            right = mid
    t = right
    for pad in (1e-7, 1e-6, 1e-5, 1e-4):
        w = w0 - (1 + pad) * t * w1
        if w @ YF <= 5 * sqrt(max(0, w @ np.array(COV, float) @ w)):
            continue
        weights = np.rint(w / max(abs(w)) * 10**8).astype(np.int64).tolist()
        if exact_ellipsoid(weights) and exact_cone(weights, lo, hi):
            return weights
    return None


def linear_rejection(ineq, a, b, low, high):
    minimum = np.where(a >= 0, low, high)
    margin = (a * minimum).sum(axis=1) - b
    for i in np.argsort(-margin)[:4]:
        if margin[i] <= 0:
            break
        exact = sum(
            c * F(float(low[j] if c >= 0 else high[j]))
            for j, c in enumerate(ineq[i][0])
        )
        if exact > ineq[i][1]:
            return int(i)
    return None


def initial_box(cap, ineq, hlower, maximum):
    upper = np.array(
        [float(up(float(maximum / hlower))), 1.0, float(up(float(RADIATION / hlower)))]
    )
    assert (
        F(float(upper[0])) >= maximum / hlower
        and F(float(upper[2])) >= RADIATION / hlower
    )
    return np.zeros(3), upper


def generate(cap, max_nodes=1000000):
    ineq, hminimum, maximum = rows(cap)
    dual = curvature_certificate(ineq)
    curvature = check_curvature(ineq, dual)
    low, high = initial_box(cap, ineq, hminimum, maximum)
    a = np.array([row[0] for row in ineq], float)
    b = np.array([row[1] for row in ineq], float)
    proof = []
    start = time.monotonic()
    counts = {"linear": 0, "cone": 0, "split": 0}

    def visit(lo, hi, depth):
        assert len(proof) < max_nodes, (
            "Certificate node budget reached; no exclusion is established"
        )
        index = linear_rejection(ineq, a, b, lo, hi)
        if index is not None:
            proof.append(["L", index])
            counts["linear"] += 1
            return
        dl, du = distances(lo, hi)
        weight = separator(dl, du)
        if weight is not None:
            proof.append(["E", weight])
            counts["cone"] += 1
            return
        axis = int(np.argmax((hi - lo) * np.array([36.0, 10.0, 123.0])))
        mid = float((lo[axis] + hi[axis]) / 2)
        assert lo[axis] < mid < hi[axis] and depth < 80
        proof.append(["S", axis, mid.hex()])
        counts["split"] += 1
        if len(proof) % 1000 == 0:
            print(
                "nodes",
                len(proof),
                counts,
                "seconds",
                round(time.monotonic() - start, 1),
                flush=True,
            )
        h = hi.copy()
        h[axis] = mid
        visit(lo, h, depth + 1)
        lower_child = lo.copy()
        lower_child[axis] = mid
        visit(lower_child, hi, depth + 1)

    visit(low, high, 0)
    return {
        "cap": str(cap),
        "curvature_lower_bound": str(curvature),
        "curvature_dual": dual,
        "initial_box": [low.tolist(), high.tolist()],
        "counts": counts,
        "elapsed_seconds": time.monotonic() - start,
        "proof": proof,
    }


def verify(record):
    cap = F(record["cap"])
    ineq, hminimum, maximum = rows(cap)
    assert check_curvature(ineq, record["curvature_dual"]) == F(
        record["curvature_lower_bound"]
    )
    low, high = initial_box(cap, ineq, hminimum, maximum)
    assert record["initial_box"] == [low.tolist(), high.tolist()]
    it = iter(record["proof"])
    counts = {"linear": 0, "cone": 0, "split": 0}

    def visit(lo, hi):
        node = next(it)
        if node[0] == "L":
            c, limit, _ = ineq[node[1]]
            assert (
                sum(v * F(float(lo[j] if v >= 0 else hi[j])) for j, v in enumerate(c))
                > limit
            )
            counts["linear"] += 1
        elif node[0] == "E":
            lower, upper = distances(lo, hi)
            assert exact_ellipsoid(node[1]) and exact_cone(node[1], lower, upper)
            counts["cone"] += 1
        else:
            assert node[0] == "S"
            axis = node[1]
            mid = float.fromhex(node[2])
            assert lo[axis] < mid < hi[axis]
            counts["split"] += 1
            h = hi.copy()
            h[axis] = mid
            visit(lo, h)
            lower_child = lo.copy()
            lower_child[axis] = mid
            visit(lower_child, hi)

    visit(low, high)
    assert next(it, None) is None and counts == record["counts"]
    return counts


def fingerprints():
    files = [
        Path(__file__),
        HERE / "DESIGN.md",
        DATA / (PREFIX + "mean.txt"),
        DATA / (PREFIX + "cov.txt"),
        Path(prior.__file__),
    ]
    return {
        str(p.relative_to(HERE.parents[2])): sha256(p.read_bytes()).hexdigest()
        for p in files
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--cap", default="1")
    args = parser.parse_args()
    path = HERE / ("cap_" + str(F(args.cap)).replace("/", "_") + ".json")
    if args.write:
        out = generate(F(args.cap))
        out["sha256"] = fingerprints()
        out["joint_coverage_lower"] = float(chi2.cdf(25, 13) - 6 * norm.sf(2.65))
        path.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    else:
        out = json.loads(path.read_text())
        assert out["sha256"] == fingerprints()
    print("Certified source-cap exclusion", out["cap"], verify(out), flush=True)


if __name__ == "__main__":
    main()

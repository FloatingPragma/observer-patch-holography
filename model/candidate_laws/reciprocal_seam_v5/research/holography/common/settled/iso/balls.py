"""Independent axial and transverse comparisons on two disjoint primary forks."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import asin, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad

from ..relay import check

HERE = Path(__file__).resolve().parent
Z = F(1, 4)
MOVES = (F(1, 5), Z, F(3, 10))
L0S = (F(1, 4), F(1, 2), F(1))
EPS = F(1, 10**12)


def curvature(p):
    return F(1, 4) / (1 - p)


def coefficient(i):
    c = F(1, 3)
    for m in range(i):
        c /= (2 * m + 3) * (2 * m + 5)
    return c


def sum_series(x, area=False, deriv=False, n=11):
    assert 0 <= x <= F(1, 2)
    q = F(0)
    for k in range(int(deriv), n + 1):
        t = (-1) ** k * coefficient(k)
        if area:
            t *= 2 * k + 3
        if deriv:
            t *= k
        q += t * x ** (k - int(deriv))
    return q


def value(p, length, area=False, n=11):
    """V/(4 pi) or A/(4 pi), lower bound for n odd and upper bound for n even."""
    return length ** (2 if area else 3) * sum_series(
        curvature(p) * length**2, area, n=n
    )


def exact_match(base, p):
    """Compare rational bounds on cap-integral series, ignoring the desired area."""
    target_lower = value(Z, base)
    target_upper = value(Z, base, n=10)
    lo = F(1, 8)
    hi = F(51, 50)
    assert value(p, lo, n=10) < target_lower <= target_upper < value(p, hi)
    if p == Z:
        return base, base
    for _ in range(44):
        mid = (lo + hi) / 2
        if value(p, mid, n=10) < target_lower:
            lo = mid
        else:
            assert value(p, mid) > target_upper
            hi = mid
    assert hi - lo < EPS
    return lo, hi


def shell_derivative(base):
    """At matched volume, dL/dp and dA/dp. Bound the truncation with the next term."""
    x = curvature(Z) * base**2
    dK = curvature(Z) / (1 - Z)
    b0 = -sum_series(x, False, True, 10)
    b1 = -sum_series(x, False, True, 11)
    c0 = -sum_series(x, True, True, 10)
    c1 = -sum_series(x, True, True, 11)
    g0 = sum_series(x, True, False, 11)
    g1 = sum_series(x, True, False, 10)
    assert F(17, 18) <= g0 <= g1 <= 1
    assert 0 < b0 <= b1 and 0 < c0 <= c1
    m0 = c0 - 2 * b1 * (1 - x * c0 / g1)
    m1 = c1 - 2 * b0 * (1 - x * c1 / g0)
    assert F(14, 225) <= m0 <= m1 <= F(71, 1000) and m1 - m0 < EPS
    slope = dK * base**3 * b0 / g1
    assert 0 < dK * base**3 * b1 / g0 - slope < EPS
    dA = -4 * pi * float(dK * base**4 * m0)
    return {
        "dL": float(slope),
        "dA": dA,
        "area_slope_over_4piL4": -float(dK * m0),
        "curvature_slope_from_finite_area": float(15 * dK * m0),
        "balance_if_binary": log(3) * (1 + dA / (2 * pi)),
    }


def integral(p, length):
    """Numerical check via direct spherical caps and their derivatives."""
    k = float(curvature(p))
    r = float(length)

    def cap(u):
        return 8 * pi / k * sin(r * sqrt(1 - u * u) * sqrt(k) / 2) ** 2

    def surface(u):
        v = r * sqrt(1 - u * u) * sqrt(k)
        return 4 * pi * r * r * (sin(v) / v if v else 1)

    return r * quad(cap, 0, 1)[0], quad(surface, 0, 1)[0]


def shell(base):
    out = {}
    for p in MOVES:
        lo, hi = exact_match(base, p)
        lower = value(p, lo, True)
        upper = value(p, hi, True, n=10)
        assert upper - lower < EPS
        r = (lo + hi) / 2
        vol, area = integral(p, r)
        assert abs(vol - 4 * pi * float(value(Z, base))) < 3e-12
        assert abs(area - 4 * pi * float(lower)) < 3e-12
        if p > Z:
            assert lo > base and upper < value(Z, base, True)
        if p < Z:
            assert hi < base and lower > value(Z, base, True, n=10)
        out[str(p)] = {"matched_L": float(r), "area": area, "volume": vol}
    return {"base": str(base), "profiles": out, "derivative": shell_derivative(base)}


FORK_PIN = "5cc55fb3b2e8f6fb2c2df29b631fab140f9583c2e4ee43d72348e034eb8ae61a"
N = 2**40
SEED = 202612171041
PLUS = (F(1, 2), F(1, 6), F(1, 3))
MINUS = (F(1, 6), F(1, 2), F(1, 3))
UNIFORM = (F(1, 3),) * 3


def chart_control(rows):
    """Independently survey affine ranks on the small, fixed receipt only."""
    v = rows["joined"].flatten()
    c, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
    z = check.stream.decode(v)
    args = (
        c,
        b,
        [(1 + d) // 2 for d in z[:3]],
        check.glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = check.glue.chart(*args)
    wide = check.glue.wide(x, *args, 1674)
    triangles = []
    for points in (x.T, wide.T):
        for axis in (1, 2):
            t = (
                check.frames.coordinates(points - check.glue.ORIGINS[0], axis)
                .reshape(len(rows), 4, 3)
                .astype(np.int64)
            )
            a, b, c, d = [t[:, k] for k in range(4)]
            tri = np.cross(b - a, c - a)
            assert int(abs(t).max()) < 10**5
            assert not np.any((tri * (d - a)).sum(axis=1))
            triangles.append(np.any(tri != 0, axis=1))
    ok = np.logical_and.reduce(triangles)
    return {
        "total": len(rows),
        "noncollinear_each": [int(u.sum()) for u in triangles],
        "noncollinear_all": int(ok.sum()),
        "first_in_all": int(np.flatnonzero(ok)[0]),
        "noncollinear_any": int(np.logical_or.reduce(triangles).sum()),
        "noncoplanar_any": 0,
    }


def selected():
    arrays = np.load(check.HERE / "examples.npz", allow_pickle=False)["fork"]
    receipt = json.loads((check.HERE / "receipt.json").read_text())
    assert (
        sha256(arrays.tobytes()).hexdigest()
        == FORK_PIN
        == receipt["fork"]["records_sha256"]
    )
    assert check.inputs()["manifest"] == receipt["inputs"]["manifest"]
    chosen = []
    used = set()
    for i, row in enumerate(arrays):
        if used.intersection(row["index"]):
            continue
        views = check.geometry(arrays[i : i + 1])
        if not views["separate_every"]:
            continue
        bg, outcome = check.verify("fork", row)
        chosen.append(
            {
                "index": i,
                "bg": bg,
                "actual": outcome,
                "views": views,
                "terminal_ranks": [check.contacts(h)[-1][0] for h in row],
            }
        )
        used.update(row["index"])
        if len(chosen) == 2:
            break
    assert len(used) == 8
    # Check native independence on the six final appointments together.
    chosen_rows = [arrays[c["index"]] for c in chosen]
    labels = []
    order = []
    for k, row in enumerate(chosen_rows):
        bg = chosen[k]["bg"]
        labels.extend([4 if bg == 0 else 5] + [3 * bg] * 3)
        for a, b in check.topology("fork"):
            [rank] = [v[0] for v in check.contacts(row[a]) if v[1] == row[b]["index"]]
            order.append((rank, a + 4 * k, b + 4 * k))
    edges = [(u, v) for _, u, v in sorted(order)]
    law = check.dynamics
    weights = {}
    for (final, field, tape), z in law.primary(labels, edges, [0] * 6).items():
        pair = tuple(
            next(i for i, c in enumerate(final[k : k + 4]) if law.LOADS[c] == 1)
            for k in (0, 4)
        )
        assert not any(field)
        weight = F(1, 2 ** sum(abs(x - y) for _, _, x, y, _ in tape))
        assert weight == F(1, 16) and abs(float(weight) - abs(z) ** 2) < 1e-14
        weights[pair] = weights.get(pair, 0) + weight
    assert len(weights) == 16 and sum(weights.values()) == 1
    return chosen, weights, chart_control(arrays)


def predictions(weights, p, y, z):
    # Select weighted records, treating the three non-D axial outcomes equally.
    a = tuple((1 - p) * u for u in y) + (p,)
    b = ((1 - z) / 3,) * 3 + (z,)
    cells = [[F(0)] * 2 for _ in range(4)]
    for (i, j), v in weights.items():
        cells[i][int(j == 3)] += v * 16 * a[i] * b[j]
    assert sum(map(sum, cells)) == 1
    return np.array(cells, float)


def observations(weights):
    rng = np.random.Generator(np.random.PCG64(SEED))
    out = []
    eps = 4 / sqrt(N) + 1e-14
    axial = (F(3, 52), Z, F(27, 52))
    h = 2 * asin(sqrt(float(axial[2]))) - pi / 3
    assert abs(h + 2 * asin(sqrt(float(axial[0]))) - pi / 3) < 1e-14
    for p, z in product(MOVES, axial):
        pairs = []
        for y in (PLUS, MINUS, UNIFORM):
            ideal = predictions(weights, p, y, z)
            counts = rng.multinomial(N, ideal.flatten()).reshape(4, 2)
            pairs.append(counts)
        plus, minus, held = pairs
        qhat = 3 * int(plus[0].sum() - minus[0].sum()) / N
        q = 1 - float(p)
        zhat = int(held[:, 1].sum()) / N
        assert abs(qhat - q) < 6 * eps
        assert abs(zhat - float(z)) < eps
        assert abs(1 - qhat - int(held[-1].sum()) / N) < 7 * eps
        assert abs(qhat / 3 - int(held[2].sum()) / N) < 3 * eps
        assert abs(qhat - 3 * int(minus[1].sum() - plus[1].sum()) / N) < 12 * eps
        out.append(
            {
                "p": str(p),
                "z": str(z),
                "counts": [c.tolist() for c in pairs],
                "q_via_A": qhat,
                "held_D": int(held[-1].sum()) / N,
                "axial_z": zhat,
                "gain_ratio_from_A": sqrt(qhat / (1 - float(Z))),
            }
        )
    # Only statistical model discrimination. Physical distances are unmeasured.
    contrasts = []
    for row in (out[-3], out[-1]):
        centre = out[-2]["q_via_A"]
        lower = sqrt((row["q_via_A"] - 6 * eps) / (centre + 6 * eps))
        upper = sqrt((row["q_via_A"] + 6 * eps) / (centre - 6 * eps))
        assert lower <= 1 <= upper
        contrasts.append([lower, upper])
    options = []
    for alpha in [0, F(2, 9), F(4, 9)]:
        ratio = 1 + float(alpha) * (0.3 - 0.25) * h**2 / 2
        assert all((lo <= ratio <= hi) == (alpha == 0) for lo, hi in contrasts)
        options.append(
            {
                "alpha": str(alpha),
                "d_scalar_half": str(F(4, 9) - 2 * alpha),
                "off_centre_ratio": ratio,
            }
        )
    return {
        "seed": SEED,
        "n": N,
        "epsilon": eps,
        "h": h,
        "control": options,
        "opposed_ratios": contrasts,
        "cohorts": out,
    }


def gram(p, y, z):
    """Information matrix from derivatives of the eight observed probabilities."""
    q = 1 - p
    matrix = np.zeros((3, 3))
    for i, prob in enumerate([q * u for u in y] + [p]):
        vx, vy = ((1, 0), (0, 1), (-1, -1), (0, 0))[i]
        for t, w in ((1, z), (-1, 1 - z)):
            a = np.array([q * vx * w, q * vy * w, t * prob], float)
            matrix += np.outer(a, a) / float(prob * w)
    return matrix


def run():
    records, weights, charts = selected()
    for p in MOVES:
        for x in (PLUS, MINUS, UNIFORM):
            for z in (Z, F(1, 2), F(1, 3)):
                g = gram(p, x, z)
                q = 1 - p
                expected = np.zeros((3, 3))
                expected[:2, :2] = float(q) * (
                    np.diag(1 / np.array(x[:2], float)) + 1 / float(x[2])
                )
                expected[2, 2] = 1 / float(z * (1 - z))
                assert np.max(abs(g - expected)) < 1e-13
    # The largest radius stays within the smooth product chart.
    limit = min(pi / 3, 2 * sqrt(0.7) * asin(1 / sqrt(3)))
    assert limit > 1.02
    return {
        "manifest": check.stream.PIN,
        "fork_sha256": FORK_PIN,
        "records": records,
        "chart_control": charts,
        "native_disjoint_outputs": len(weights),
        "transverse_ratio": [sqrt(float((1 - p) / (1 - Z))) for p in MOVES],
        "samples": observations(weights),
        "balls": [shell(r) for r in L0S],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    target = HERE / "matched.json"
    value = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.write:
        target.write_text(value)
    else:
        assert target.read_text() == value
    print(result["balls"][-1], result["samples"]["cohorts"][-1])


if __name__ == "__main__":
    main()

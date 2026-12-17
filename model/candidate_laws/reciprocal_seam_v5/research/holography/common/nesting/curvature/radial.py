"""Curvature and common energy from concentric changes on the same source."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import acosh, exp, pi, tan, ulp
from pathlib import Path

from flint import arb, ctx

from .. import compare

HERE = Path(__file__).resolve().parent
R = compare.RADII
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"


def x(r, k):
    if k == 0:
        return r
    if isinstance(k, arb):
        return 2 * (k * r / 2).tan() / k
    return 2 * tan(k * float(r) / 2) / k


def interpolate(points):
    a = points[0] / points[1]
    b = points[2] / points[1]
    return a * (b * b - 1) / (b * b - a * a), b * (1 - a * a) / (b * b - a * a)


def residual(s, points):
    """Least common absolute entry error at these radii, allowing signed sources."""
    vals = []
    for i, j, k in combinations(range(len(s)), 3):
        p, q = interpolate([points[t] for t in (i, j, k)])
        vals.append(abs(s[j] - p * s[i] - q * s[k]) / (1 + p + q))
    return max(vals)


def invert_positive(radii, slopes):
    """Numerical three-reading inverse on the static branch. Error checks use arb."""
    a, b, c = map(float, radii)
    u, v, w = map(float, slopes)
    tol = 32 * ulp(max(abs(u), abs(v), abs(w)))
    if not (0 < a < b < c and 0 < u and w + tol >= u * (c / a)):
        raise ValueError("Infeasible positive endpoints")

    def feasible(k):
        return w * x(a, k) >= u * x(c, k)

    def discrepancy(k):
        p, q = interpolate([x(r, k) for r in (a, b, c)])
        return v - p * u - q * w

    if abs(discrepancy(0.0)) <= tol:
        return 0.0
    lo, hi = 0.0, pi / (2 * c)
    if not feasible(hi):
        for _ in range(60):
            mid = (lo + hi) / 2
            if feasible(mid):
                lo = mid
            else:
                hi = mid
        lo, hi = 0.0, lo
    if hi < pi / (2 * c) and abs(discrepancy(hi)) <= tol:
        return hi
    if (
        discrepancy(lo) > 0
        or discrepancy(hi) < 0
        or (discrepancy(hi) == 0 and hi == pi / (2 * c))
    ):
        raise ValueError("Middle reading outside static branch")
    for _ in range(60):
        mid = (lo + hi) / 2
        if discrepancy(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def recover_ratios(rows):
    """Three pairs of independent source contrasts at three radii, order increasing."""
    if len(rows) != 3:
        raise ValueError("Expected three radii")
    a, c, b = [u * y - v * z for (u, v), (z, y) in combinations(rows, 2)]
    if a < 0:
        a, b, c = -a, -b, -c
    if not (a > 0 and b > 0 and c > a + b):
        raise ValueError("Incompatible full-rank moment comparisons")
    return exp(acosh((c * c + b * b - a * a) / (2 * b * c))), exp(
        acosh((c * c + a * a - b * b) / (2 * a * c))
    )


def slopes(row):
    _, _, _, d, *labels = row
    out = []
    for label in labels:
        parts = tuple(tuple(map(int, l.split("."))) for l in label.split("/"))
        base = compare.power(parts)
        assert sum(parts[0]) == d
        out.append((arb(base.numerator) / base.denominator).log() / (d * (d - 1)))
    return out


def classify(records):
    """Uniform lower bounds across the full flat and static positive-curvature family."""
    counts = Counter()
    t = arb(2).log()
    u = (arb(3) / 2).log()
    floor = (t - u) * 11 / 318
    profiles = []
    for row in records:
        s = slopes(row)
        if all(a == 0 for a in s):
            key = "unidentified_zero"
        elif all(tag == row[4] for tag in row[4:]) and s[0] > 0:
            assert row[0] == "changes"
            key = "constant"
            assert max(
                (b - a) * (c - b) / ((b + a) * (b + c))
                for a, b, c in combinations(R, 3)
            ) == F(11, 318)
            assert abs(residual(s, list(map(aval, R))) - 11 * s[0] / 318) < arb("1e-40")
            assert s[0] >= arb(".28768")
        elif s[2] < 0 and s[1] > 0 and s[3] == 0:
            key = "negative_third"
            assert abs(s[2]) / 2 > floor
        elif s[2] == 0 and s[3] == 0:
            # Use (2,3,4) if the second entry is present, else (1,2,4).
            key = "two_terminal_zeros"
            lead = abs(s[1] if s[1] != 0 else s[0])
            assert lead * 7 / 55 > floor
        else:
            raise ValueError(row)
        counts[key] += 1
        profiles.append((row, s))
    return counts, profiles, floor


def rank_certificate(profiles):
    own = {(r[1], r[2]): s for r, s in profiles if r[0] == "own"}
    basis = [(220, 208), (178, 172), (144, 140)]
    a, b = arb(2).log(), (arb(3) / 2).log()
    for pair, expected in zip(
        basis, ((a, 0, 0), (a, a, 0), (b, b, -a / 3)), strict=True
    ):
        assert all(
            abs(y - z) < arb("1e-40")
            for y, z in zip(own[pair][:3], expected, strict=True)
        )
    assert len(own) == 98 and all(row[3] == 0 for row in own.values())
    # A common perturbation of each column, with entry size at most the sharp floor.
    m = 3 * (1 + b / a)
    for p, q, r, _ in own.values():
        assert abs(p - 2 * q - m * r) < a + arb("1e-40")
    return {"columns": basis, "distance_to_rank_two": float(a / (3 + m))}


def outer_pair(profiles):
    t = arb(2).log()
    u = (arb(3) / 2).log()
    for row, s in profiles:
        a, b = s[2:]
        if row[0] == "changes":
            assert abs(a - b) < arb("1e-40")
            assert min(abs(a - z) for z in [t, u, t - u]) < arb("1e-40")
        if row[0] == "own":
            assert b == 0 and min(abs(a - z) for z in [0, -t / 3, -t / 6]) < arb(
                "1e-40"
            )
        if row[0] == "joint":
            assert a == 0 and b == 0
    rho = (arb.pi() * 3 / 8).sin()
    return {
        "common_energy_changes_infimum": float(u * (1 - rho) / (2 * (1 + rho))),
        "common_energy_own_min": float(t / 14),
        "joint_at_zero_error": "forces E=0",
    }


def aval(y):
    return arb(y.numerator) / y.denominator


def controls():
    radii = list(map(aval, R))
    X = [x(r, arb(1) / 2) for r in radii]
    source = [a - 1 / (8 * a) for a in X]
    assert X[0] ** 2 > arb(1) / 8
    e = arb("1e-5")

    def contrast(k, j):
        pts = [x(r, k) for r in radii]
        assert (source[-1] - e) / (source[0] + e) > pts[-1] / pts[0]
        p, q = interpolate([pts[0], pts[j], pts[-1]])
        return (source[j] - p * source[0] - q * source[-1]) / (1 + p + q)

    lo = arb(499) / 1000
    hi = arb(501) / 1000
    assert contrast(lo, 1) < -e and contrast(hi, 1) > e
    assert abs(contrast(arb(1) / 2, 2)) < arb("1e-40")
    assert residual(source, radii) > arb(".0099")
    recovered = invert_positive(
        [R[i] for i in (0, 1, 3)], [source[i] for i in (0, 1, 3)]
    )
    assert 0.499 < recovered < 0.501
    a, b = arb(3) / 4, arb(3) / 8
    for r in radii:
        alias = (-1 - (a * r).cos()) / ((a * r).sin() * a)
        assert abs(alias + (b * r).cos() / (2 * b * (b * r).sin())) < arb("1e-40")
    return {
        "synthetic_positive": [float(x) for x in source],
        "assumed_entry_bound": float(e),
        "three_point_inverse_rounded": round(recovered, 10),
        "k_bracket": [float(lo), float(hi)],
        "discarded_k_flat_error": float(residual(source, radii)),
        "held_index": 3,
        "signed_alias": [float(a), float(b)],
    }


def evaluate():
    reading = compare.screen()
    assert reading["files"]["manifest.json"] == PIN
    frozen = json.loads((compare.HERE / "records.json").read_text())
    assert reading["pairs"] == frozen["pairs"] and reading["cuts"] == frozen["cuts"]
    assert R == (F(3, 4), F(21, 20), F(6, 5), F(8, 5))
    with ctx.workprec(180):
        counts, profiles, floor = classify(reading["pairs"])
        return {
            "input_sha256": reading["files"],
            "radii": list(map(str, R)),
            "counts": dict(counts),
            "sharp_infimum_nonzero": float(floor),
            "own_rank": rank_certificate(profiles),
            "outer_pair": outer_pair(profiles),
            "controls": controls(),
        }


if __name__ == "__main__":
    data = evaluate()
    (HERE / "result.json").write_text(json.dumps(data, indent=2) + "\n")
    print(data)

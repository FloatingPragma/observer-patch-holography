"""First spatial gradients only. Which metric responses can share fixed rulers?"""

import json
from pathlib import Path

import numpy as np
from flint import arb, arb_mat, ctx

from . import source_bounds as source
from . import spot_bounds as sb

OUT = Path(__file__).with_suffix(".json")


def tensors(filters, mid, slopes, arm):
    p = mid[0]
    u = slopes[0] / p
    x = filters @ mid
    a = (filters @ slopes - x * u) / p
    if arm:
        return (a * p) @ a.T, (a * (-3 * u * p)) @ a.T
    return x @ (x / p).T, (x * u) @ (x / p).T + a @ x.T + x @ a.T


def invariants(data, panel, arm, eps, gain_error):
    values = np.array(panel["frequencies"])
    rates = np.array([arb(str(x), eps) for x in values.flat]).reshape(values.shape)
    assert all(x > 0 for x in rates.flat)
    lo, hi = rates
    mid, slopes = (lo + hi) / 2, 6 * (hi - lo)
    _, filters, _ = sb.filters(data, gain_error)
    # Nominal axes are only a conditioning aid. Any fixed invertible matrix works.
    g, h = tensors(filters.astype(float), mid.astype(float), slopes.astype(float), arm)
    w = np.linalg.inv(np.linalg.cholesky(g))
    estimates, v = np.linalg.eigh(w @ h @ w.T)
    basis = arb_mat((v.T @ w).tolist())
    assert basis.det().abs_lower() > 0
    g, h = tensors(np.array(basis.tolist()) @ filters, mid, slopes, arm)
    metric = arb_mat(g.tolist())
    assert metric.det() > 0
    slope = arb_mat(h.tolist())
    trace = (metric.inv() * slope).trace()
    delta = arb("0.0007" if arm else "0.00003")
    roots = []
    for i, x in enumerate(estimates):
        z = arb(float(x))
        for sign in (-1, 1):
            q = (slope - metric * (z + sign * delta)).det()
            assert sign * (-1) ** (i + 1) * q > 0, (i, x, q, sign)
        roots.append(arb(z, delta))
    a, b, c = roots
    assert a < b < c
    left, right = b - a, c - b
    assert left < right or right < left
    return trace, min(left, right) / (c - a)


def report():
    data = source.read()
    eps, gain_error = "2e-10", "1e-8"
    assert data["frequency_cut"] == 12 and data["site_order"] == "ABCDEFGHI"
    assert list(map(float, data["source_rates"])) == [1 / 4, 5 / 12]
    # Rounding out to fixed endpoints keeps the replay independent of BLAS.
    limits = [
        ("-1.236", "-1.234", "0.1368", "0.1376"),
        ("-1.752", "-1.750", "0.2459", "0.2468"),
        ("-0.0006", "0.0006", "0.2938", "0.2947"),
        ("-0.288", "-0.286", "0.2470", "0.2478"),
        ("0.1051", "0.1053", "0.2685", "0.2692"),
        ("0.1277", "0.1278", "0.2159", "0.2166"),
        ("0.1598", "0.1600", "0.1684", "0.1691"),
        ("0.1646", "0.1648", "0.1968", "0.1975"),
    ]
    settings = [(a, x) for a in (True, False) for x in data["panels"]]
    cases = []
    with ctx.workprec(128):
        for (arm, entry), edges in zip(settings, limits, strict=True):
            t, q = invariants(data, entry, arm, eps, gain_error)
            cases.append(
                dict(
                    reader="label" if arm else "position",
                    tag=entry["tag"],
                    initial_GH=entry["initial_GH"],
                    trace=sb.bound(t, edges[:2]),
                    gap_ratio=sb.bound(q, edges[2:]),
                )
            )
        for key in ("trace", "gap_ratio"):
            pairs = sorted((arb(x[key][0]), arb(x[key][1])) for x in cases)
            assert all(a[1] < b[0] for a, b in zip(pairs, pairs[1:]))
    return dict(
        scope="Cut 12. Fixed frame, isotropic length drift and nonsingular dial regraduation.",
        source=source.source_metric.OUT.name,
        manifest_sha256=data["manifest_sha256"],
        probability_abs_error=eps,
        gain_abs_error=gain_error,
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

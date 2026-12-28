"""Certify the largest allowed triangle and test its change between source groups."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import ceil, isqrt, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_triangle import load, site_books  # noqa: E402
from perimeter import dot  # noqa: E402


def inequalities(record):
    # In semiperimeter deficits x,y,z the sides are y+z,x+z,x+y.
    return [
        ((m[1] + m[2], m[0] + m[2], m[0] + m[1]), span)
        for m, span in record["inequalities"]
    ]


def propose(rows):
    import numpy as np
    from scipy.optimize import linprog, minimize

    coefficients = np.array([m for m, _ in rows], dtype=float)
    right = np.array([span for _, span in rows], dtype=float)

    def objective(x):
        return -np.log(x).sum() - np.log(x.sum())

    def gradient(x):
        return -1 / x - 1 / x.sum()

    start = np.full(3, 0.5 * min(right / coefficients.sum(axis=1)))
    fitted = minimize(
        objective,
        start,
        jac=gradient,
        method="SLSQP",
        bounds=[(1e-9, None)] * 3,
        constraints=[
            dict(
                type="ineq",
                fun=lambda x: right - coefficients @ x,
                jac=lambda x: -coefficients,
            )
        ],
        options={"ftol": 1e-12, "maxiter": 300},
    )
    # Both bounds below are verified with rational arithmetic. No optimizer
    # success flag substitutes for a feasible shape and a supporting plane.
    x = [Q(round(float(v) * 10**8), 10**8) for v in fitted.x]
    scale = max([Q(1), *(dot(m, x) / span for m, span in rows)])
    x = [v / scale for v in x]
    c = [1 / sum(x) + 1 / v for v in x]
    dual = linprog(
        [-float(v) for v in c], A_ub=coefficients, b_ub=right, method="highs"
    )
    assert dual.success
    weights = {
        i: Q(ceil(-float(z) * 10**9), 10**9)
        for i, z in enumerate(dual.ineqlin.marginals)
        if z < 0
    }
    scale = max(
        [
            Q(1),
            *(
                c[j] / sum(w * rows[i][0][j] for i, w in weights.items())
                for j in range(3)
            ),
        ]
    )
    return dict(
        witness=list(map(str, x)),
        weights={str(i): str(w * scale) for i, w in weights.items()},
    )


def enclose(rows, cert):
    x = list(map(Q, cert["witness"]))
    assert min(x) > 0 and all(dot(m, x) <= span for m, span in rows)
    weights = {int(i): Q(v) for i, v in cert["weights"].items()}
    assert all(0 <= i < len(rows) and w >= 0 for i, w in weights.items())
    c = [1 / sum(x) + 1 / v for v in x]
    assert all(
        sum(w * rows[i][0][j] for i, w in weights.items()) >= c[j] for j in range(3)
    )
    bound = sum(w * rows[i][1] for i, w in weights.items())
    lo_squared = sum(x) * prod(x)
    hi_squared = lo_squared * (bound / 4) ** 4
    # Integer square root gives rigorously outward-rounded area endpoints.
    den = 10**9
    lo = isqrt((lo_squared * den**2).__floor__())
    hi = isqrt((hi_squared * den**2).__floor__()) + 1
    assert 0 <= lo <= hi and hi - lo < 500
    return lo, hi


def run(record):
    data = load(HERE / "triangle-readings.json.gz")
    dest = HERE / "area-certificates.json"
    saved = {} if record else json.loads(dest.read_text())
    totals = {}
    for branch in ("jointPerimeter", "acrossGrants"):
        for seed in range(1499, 1504):
            groups = {0: [], 1: []}
            for m in range(16):
                key = f"{seed}/{m}"
                rows = inequalities(data[key][branch])
                tag = f"{key}/{branch}"
                if record:
                    saved[tag] = propose(rows)
                lo, hi = enclose(rows, saved[tag])
                sites = site_books(seed, m)
                sign = (
                    sum(
                        sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)
                    )
                    % 2
                )
                groups[sign].append((lo, hi))
            even, odd = groups[0], groups[1]
            assert len(even) == len(odd) == 8
            denom = 8 * 10**9
            contrast = [
                Q(sum(a for a, b in odd) - sum(b for a, b in even), denom),
                Q(sum(b for a, b in odd) - sum(a for a, b in even), denom),
            ]
            mean_odd_upper = Q(sum(b for a, b in odd), denom)
            totals[f"{seed}/{branch}"] = dict(
                oddMinusEvenArea=list(map(str, contrast)),
                lowerCalibrationInLn3=str(1 / (2 * mean_odd_upper)),
                rangeInBillionths=[
                    min(a for a, b in even + odd),
                    max(b for a, b in even + odd),
                ],
            )
    if record:
        dest.write_text(json.dumps(saved, indent=2) + "\n")
    return totals


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(args.record), indent=2) + "\n"
    out = HERE / "area-results.json"
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    print("All 160 extremal area bounds and ten signed source comparisons certified.")

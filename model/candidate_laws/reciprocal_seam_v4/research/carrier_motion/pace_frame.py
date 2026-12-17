"""Estimate effective dimension without supplying a dimension bound.

Input consists of pooled colour counts at one observer. Only ranges to
the four chosen anchors are used in the fit. Rounding suggests one
witness, never a restriction on the other allowed realizations.
"""

import json
from itertools import combinations, combinations_with_replacement
from math import sqrt

import numpy as np
import sympy as sp

from . import cell_space as cell
from .registration import HERE, digest

SOURCE = HERE / "cell_probe.json"
PAIRS = tuple(combinations(range(7), 2))
FIT = tuple(combinations_with_replacement(range(3), 2))
UNIT = 10**8
E = sp.Rational(73, 10**6)
DIFF = sp.Rational(1, 10000)
GAP = sp.Rational(49, 1000)
TOL = sp.Rational(26, 10**6)


def read():
    record = json.loads(SOURCE.read_bytes())
    assert cell.errors(record)[0] < float(E)
    return record


def measured(record, p):
    d = sp.zeros(7)
    n = record["range_trials"]
    if {tuple(pair) for pair in record["pairs"]} != set(PAIRS):
        raise ValueError("Missing comparison")
    if len(p["range_counts"]) != len(PAIRS):
        raise ValueError("Wrong number of comparisons")
    for (a, b), k in zip(record["pairs"], p["range_counts"], strict=True):
        if type(k) is not int or not 0 <= k <= n:
            raise ValueError("Invalid count")
        d[a, b] = d[b, a] = sp.Rational(
            3 * record["degree"] ** 2 * (2 * k - n), 128 * n
        )
    return d


def positive(a):
    return all(a[:i, :i].det() > 0 for i in range(1, a.rows + 1))


def grid(d, anchors):
    """Infer barycentric coordinates by polarization against the anchors."""
    o, *a = anchors
    if len(set(anchors)) != 4:
        raise ValueError("Four distinct names required")
    B = sp.Matrix(7, 3, lambda i, j: (d[i, o] + d[o, a[j]] - d[i, a[j]]) / 2)
    S = B.extract(a, range(3))
    if not positive(S):
        raise ValueError("Anchor distances have no positive frame")
    trial = B * S.inv()
    Z = trial.applyfunc(lambda x: sp.Integer(round(x)))
    rounding = max(map(abs, trial - Z))
    return Z, rounding


def range_matrix(z, G):
    g = z * G * z.T
    return sp.Matrix(z.rows, z.rows, lambda i, j: g[i, i] + g[j, j] - 2 * g[i, j])


def propose(d, anchors):
    z, rounding = grid(d, anchors)
    use = [(i, j) for i, j in PAIRS if i in anchors or j in anchors]
    a = sp.Matrix(
        [
            [
                (z[i, k] - z[j, k]) * (z[i, l] - z[j, l]) * (1 if k == l else 2)
                for k, l in FIT
            ]
            for i, j in use
        ]
    )
    if a.rank() != 6:
        raise ValueError("The proposed basis does not span the survey")
    params = (a.T * a).inv() * a.T * sp.Matrix([d[i, j] for i, j in use])
    G = sp.zeros(3)
    for (i, j), x in zip(FIT, params, strict=True):
        G[i, j] = G[j, i] = sp.Rational(round(UNIT * x), UNIT)
    if not positive(G):
        raise ValueError("The proposed metric is not positive")
    return z, G, rounding


def verify(d, z, G):
    # Use the full table including the three held pairs. No float test.
    delta = max(map(abs, range_matrix(z, G) - d))
    if delta >= TOL or delta + E >= DIFF:
        raise ValueError("A measured distance rejects this witness")
    J = sp.eye(7) - sp.ones(7) / 7
    slack = z.T * J * z - GAP * G.inv()
    if not positive(G) or not positive(slack):
        raise ValueError("Third singular value is not certified")
    return delta


def frame(record, p):
    d = measured(record, p)
    anchors = p["anchors"]
    z, G, rounding = propose(d, anchors)
    gap = verify(d, z, G)
    distances = range_matrix(z, G)
    held = {
        str(i + 1) + str(j + 1): [float(distances[i, j]), float(d[i, j])]
        for i, j in PAIRS
        if i not in anchors and j not in anchors
    }
    basis = np.linalg.cholesky(np.array(G, dtype=float))
    X = np.array(z, dtype=float) @ basis
    return {
        "home": p["observer"],
        "anchors_zero_based": anchors,
        "grid": np.array(z, dtype=int).tolist(),
        "rounding_max": float(rounding),
        "metric_numerator": np.array(G * UNIT, dtype=int).tolist(),
        "held_forecast_and_measurement": held,
        "max_residual": float(gap),
        "positions": X.tolist(),
    }


def align(first, second, names):
    """Rigid correspondence from four shared positions. Preserve reflections."""
    X = np.asarray(first["positions"])
    Y = np.asarray(second["positions"])
    i, *q = names
    M = np.linalg.solve(X[q] - X[i], Y[q] - Y[i])
    u, sv, v = np.linalg.svd(M)
    R = u @ v
    shift = Y[i] - X[i] @ R
    res = np.linalg.norm(X @ R + shift - Y, axis=1)
    return {
        "shared_zero_based": names,
        "orthogonal": R.tolist(),
        "translation": shift.tolist(),
        "unrestricted_scales": sv.tolist(),
        "max_position_discrepancy": float(max(res)),
        "max_vector_discrepancy": float(
            max(np.linalg.norm((X[i] - X[j]) @ R - (Y[i] - Y[j])) for i, j in PAIRS)
        ),
        "reserved_position_discrepancies": {
            str(i + 1): float(r) for i, r in enumerate(res) if i not in names
        },
    }


def rebuild(panel):
    return sp.Matrix(panel["grid"]), sp.Matrix(panel["metric_numerator"]) / UNIT


def run():
    rec = read()
    panels = [frame(rec, p) for p in rec["panels"]]
    residuals = [
        [float(verify(measured(rec, q), *rebuild(p))) for q in rec["panels"]]
        for p in panels
    ]
    delta = 3 * float(DIFF)
    lo = float(GAP) - delta
    # For an arbitrary compatible embedding the orthogonal part costs
    # sqrt(delta). Along the three axes, split off the in-plane square
    # root error and the leakage of the mixed block.
    projected = delta * (1 / sqrt(lo) + 1 / (sqrt(lo) + sqrt(float(GAP))))
    assert sqrt(lo) > 0.22 and sqrt(delta) < 0.0174 and projected < 0.0021
    return {
        "source": rec["source"],
        "survey_sha256": digest(SOURCE),
        "scope": "Two independent estimates. Simulated counts under the material echo calibration. Statements about all Euclidean fits at the indicated resolution, including higher-dimensional completions.",
        "squared_range_allowance": float(E),
        "metric_denominator": UNIT,
        "panels": panels,
        "worst_residual_by_witness_and_survey": residuals,
        "common": align(*panels, [0, 1, 2, 6]),
        "third_singular_lower": sqrt(lo),
        "fourth_singular_upper": sqrt(delta),
        "projected_operator_error": projected,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))

"""Finite surface-history reconstruction. No coordinate table or generator as input."""

import json
from itertools import combinations

import numpy as np
import sympy as sy

from . import rail_modes as modes
from .rail_motion import directions, prefix, read
from .registration import HERE, digest

ANCHORS = (1, 2, 7)
ROOT = "Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean"


def gram(trits, side, edges):
    # First select the signed contrasts by the proved finite alphabet test.
    rows, radius, miss = directions(trits, side)
    c = sy.sqrt(5) / 5
    book = {float(a): a for a in (c, -c, sy.Integer(1), sy.Integer(-1))}
    S = sy.Matrix(
        [[book[min(book, key=lambda t: abs(t - x))] for x in row] for row in rows]
    )
    assert abs(np.array(S.evalf(), float) - rows).max() < 1e-13
    H = sy.Matrix(-prefix(edges)) * S / 2
    G = H * H.T
    return G.applyfunc(sy.expand), {"max_error": radius, "max_miss": miss}


def spatial(G):
    # All tests over Q(sqrt(5)). The only matrix factor needed is 3 by 3.
    P = sy.eye(G.rows)[list(ANCHORS), :]
    M = P * G * P.T
    minors = [sy.simplify(M[:n, :n].det()) for n in (1, 2, 3)]
    if any(a.is_positive is not True for a in minors):
        raise ValueError("No independent anchor triple")
    K = (G * P.T * M.inv()).applyfunc(sy.simplify)
    if not G.is_symmetric() or not (K * P * G - G).applyfunc(sy.expand).is_zero_matrix:
        raise ValueError("Anchor rows do not span the survey")
    assert P * K == sy.eye(3)
    # Numeric display only after the exact identities have been checked.
    A = np.linalg.cholesky(np.asarray(M.evalf(), dtype=float))
    X = np.asarray(K.evalf(), dtype=float) @ A
    np.testing.assert_allclose(X @ X.T, np.asarray(G.evalf(), dtype=float), atol=1e-12)
    return X, {
        "anchors": list(ANCHORS),
        "block": str(M),
        "leading_minors": list(map(str, minors)),
        "coefficients": [list(map(str, K.row(i))) for i in range(K.rows)],
        "gram": [list(map(str, G.row(i))) for i in range(G.rows)],
        "positions": X.tolist(),
        "absolute_volume": float(sy.sqrt(minors[-1]) / 6),
    }


def sharp(table, shots):
    # Integer numerators in common units. Include normalization and both quadratures.
    a = 2 * np.asarray(table, dtype=np.int64) - shots
    even = (a[:, :, 0] + a[:, :, 1]).reshape(11, 6)
    odd = (a[:, 1:, 0] - a[:, 1:, 1]).reshape(11, 4)
    return sy.Matrix(
        np.c_[np.full(11, 2 * shots, dtype=np.int64), even, odd].tolist()
    ) / (2 * shots)


def maxabs(matrix):
    return max(abs(x) for x in matrix)


def certify(D, Y, target, eps):
    if D.det() == 0:
        raise ValueError("Indistinguishable sharp calibrations")
    B = D.inv()
    W = Y * B
    assert D * B == sy.eye(11) and W * D == Y and min(W) >= 0
    assert W * sy.ones(11, 1) == sy.ones(11, 1)
    D2, Y2 = target
    held = W * D2
    err = maxabs(held - Y2)
    if err > eps:
        raise ValueError("No cross-panel witness within receiver errors")
    # These are inferred candidate exact reports, not the central sampled frequencies.
    assert held * D2.inv() == W
    return W, {
        "smallest_weight": float(min(W)),
        "cross_error_exact": str(err),
        "cross_error": float(err),
        "own_calibration_determinant": str(D.det()),
    }


def make():
    a = read("rail_signals")
    d = read("rail_dials")
    assert digest(HERE / "rail_signals.json") == d["signals_sha256"]
    assert a["guide"] == d["guide"]
    step = read("rail_proper")
    matched = read("rail_match")
    assert matched["inputs"]["rail_dials.json"] == digest(HERE / "rail_dials.json")
    G = {}
    scores = {}
    table = {}
    for h, side in [("P", 1), ("Q", -1)]:
        G[h], scores[h] = gram(a["panels"][h]["trits"], side, a["edges"])
        row = d["panels"]["outward"][h]
        table[h] = tuple(
            sharp(row[key], d["shots"]) for key in ("calibrated", "unknown")
        )
    assert G["P"] == G["Q"]
    X, chart = spatial(G["P"])
    eps = sy.Rational(4266, 10**8)
    assert float(eps) < modes.units(d)[1]
    du, dv = step["modular_step"]
    for h, k in [("P", "Q"), ("Q", "P")]:
        W, out = certify(*table[h], table[k], eps)
        means = np.array(W, dtype=float) @ X
        # Compare all independent squared ranges after the inversion.
        dist = 300 * (
            2 * np.asarray(d["panels"]["outward"][h]["ranges"]) / d["shots"] - 1
        )
        predicted = [np.sum((X[i] - X[j]) ** 2) for i, j in combinations(range(11), 2)]
        miss = float(max(abs(predicted - dist)))
        assert miss <= 300 * modes.units(d)[1]
        # Difference columns multiplied by the two allowed clock factors.
        delta = np.diff(means, axis=0)
        speeds = np.linalg.norm(delta, axis=1)
        scores[h].update(
            out,
            held_squared_range_miss=miss,
            means=means.tolist(),
            mean_displacements=delta.tolist(),
            candidate_speed_by_clock=np.c_[speeds / dv, speeds / du].tolist(),
        )
    return {
        "scope": "2a and 2b. Exact chart under discrete signed calibration. Two exact witnesses to common reports within the sampled boxes. Velocity conversion conditional on matched G clock. No proper length assumed.",
        "source": {
            k: a[k] for k in ("release", "seed", "run", "guide", "manifest_sha256")
        },
        "inputs": {
            k + ".json": digest(HERE / (k + ".json"))
            for k in ("rail_signals", "rail_dials", "rail_match", "rail_proper")
        },
        "theorem": ROOT,
        "theorem_sha256": digest(HERE.parents[4] / ROOT),
        "calibrated_sign_radius": modes.units(d)[1],
        "common_clock_step": [du, dv],
        "survey": chart,
        "panels": scores,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

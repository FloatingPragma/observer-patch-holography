"""Detector-only inverse. No law, station identifiers, amplitudes or arm labels."""

import json
from fractions import Fraction as F
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
Q = 2**27
EPS = F(12, 10**6)


def maxrow(a):
    return max(abs(a).sum(axis=1))


def fixed(a):
    return np.rint(a * Q).astype(np.int64).astype(object)


def fit(data):
    shots = data["shots"]

    def screen(name):
        a = data[name]
        return np.array([[shots, *row] for row in a], dtype=object)

    a = screen("cal_in")
    b = np.array(data["cal_out"], dtype=object)
    u = screen("test_in")
    assert a.shape == (25, 49) and b.shape == (25, 29) and u.shape[1] == 49
    assert all(np.all((v >= 0) & (v <= shots)) for v in [a, b, u])
    right = np.linalg.pinv(a.astype(float) / shots)
    r = fixed(right)
    w = fixed(right @ (b.astype(float) / shots))
    unit = Q * shots
    residual = F(maxrow(np.eye(25, dtype=object) * unit - a @ r), unit)
    eta = EPS * F(abs(r).sum(), Q)
    assert eta + residual < 1
    size = [
        (F(val, unit) + eta) / (1 - residual - eta) for val in abs(u @ r).sum(axis=1)
    ]
    miss = [F(v, unit) for v in abs(b * Q - a @ w).max(axis=0)]
    norm = [F(v, Q) for v in abs(w).sum(axis=0)]
    limits = [
        [c * m + (1 + c) * EPS * (1 + g) for m, g in zip(miss, norm, strict=True)]
        for c in size
    ]
    bounds = [
        [-((-v.numerator * 10**9) // v.denominator) for v in row] for row in limits
    ]
    assert max(max(row) for row in bounds) < 10**8
    return {
        "weight_unit": Q,
        "inverse": r.tolist(),
        "weights": w.tolist(),
        "coefficient_bound_max": float(max(size)),
        "right_residual": float(residual),
        "noise_factor": float(eta),
        "max_weight_norm": float(max(norm)),
        "prediction_unit": unit,
        "predictions": (u @ w).tolist(),
        "allowance_billionths": bounds,
    }


if __name__ == "__main__":
    result = fit(json.loads((ROOT / "train.json").read_text()))
    (ROOT / "prediction.json").write_text(
        json.dumps(result, separators=(",", ":")) + "\n"
    )
    print({k: v for k, v in result.items() if not isinstance(v, list)})

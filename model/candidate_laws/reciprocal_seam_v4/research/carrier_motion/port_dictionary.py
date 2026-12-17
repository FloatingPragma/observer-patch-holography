"""Transfer 35 observed means to a second receiver and to fresh arrival tests.

Only calibration counts and the observer's own record enter an inverse.
Integer products certify the rank for every matrix in the sampling box.
"""

import json

import numpy as np

from .port_prediction import EPS, signed
from .registration import HERE, digest

UNIT = 2**65
BOX = (11 * UNIT + 10**10 - 1) // 10**10
DEN = 10**6


def certificate(counts, unit=False):
    a = np.array(counts, dtype=object).T - UNIT
    if unit:
        a = np.vstack([np.full(a.shape[1], UNIT, dtype=object), a])
    n = len(a)
    assert a.shape == (n, n) and max(map(abs, a.flat)) <= UNIT
    b = np.rint(np.linalg.inv(a.astype(float) / UNIT) * DEN).astype(int).astype(object)
    residue = b @ a - UNIT * DEN * np.eye(n, dtype=object)
    # ||I-BR||_infty < .001 also for any true response within BOX
    # counts of each entry. R is invertible by the geometric series.
    r = max(
        sum(abs(x)) + n * BOX * sum(abs(y)) for x, y in zip(residue, b, strict=True)
    )
    assert 1000 * r < DEN * UNIT
    inv_bound = max(sum(abs(row)) for row in b) * UNIT / (DEN * UNIT - r)
    return {
        "rank": n,
        "numerator": int(r),
        "denominator": DEN * UNIT,
        "inverse_norm_bound": inv_bound,
    }


def matrix(x):
    return np.vstack([np.ones(36), signed(x["calibration"]).T])


def predict(own, other, pilots):
    proof = certificate(own["calibration"], True)
    base = matrix(own)
    other_base = matrix(other)
    det = (signed(pilots["free_standards"]) + 1) / 2
    inv = np.linalg.inv(base)
    compare = other_base @ inv
    count = det.reshape(36, -1).T @ inv
    bounds = []
    ans = {}
    for name, v in own["blind"].items():
        obs = np.r_[1.0, signed(v)]
        # If c are the exact comparison coefficients, then
        # ||c - inv obs||_1 <= 36 ||inv||_inf eps (1 + ||c||_1).
        cap = (
            EPS
            * (1 + np.linalg.norm(inv @ obs, ord=1))
            / (1 - 36 * proof["inverse_norm_bound"] * EPS)
        )
        tol = cap * (1 + np.abs(count).sum(axis=1))
        tol2 = cap * (1 + np.abs(compare[1:]).sum(axis=1))
        peer = compare[1:] @ obs
        bounds.append(np.max(tol))
        ans[name] = {
            "peer": peer.tolist(),
            "peer_budget": tol2.tolist(),
            "free": (count @ obs).reshape(-1, 9).tolist(),
            "free_budget": tol.reshape(-1, 9).tolist(),
        }
    return {
        "certificate": proof,
        "coherent_certificate": certificate(pilots["basis"]),
        "max_budget": max(bounds),
        "map": compare.tolist(),
        "predictions": ans,
    }


def make():
    inputs = [HERE / (s + ".json") for s in ("port_patch", "port_phase")]
    trial, pilot = [json.loads(x.read_bytes()) for x in inputs]
    assert trial["pilot_sha256"] == digest(inputs[1])
    assert trial["attempts"] == pilot["attempts"] == 2**66
    assert trial["manifest_sha256"] == pilot["manifest_sha256"]
    return {
        "manifest_sha256": trial["manifest_sha256"],
        "patch_sha256": digest(inputs[0]),
        "teams": {
            t: predict(trial["teams"][t], trial["teams"][u], pilot["teams"][t])
            for t, u in ("PT", "TP")
        },
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

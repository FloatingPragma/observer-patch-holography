"""Ordered Maxwell comparisons and late exterior means for the same blind trials."""

import json
from itertools import combinations
from math import exp

import numpy as np

from . import outer_echo as out
from .outer_check import read
from .registration import HERE, digest

PIN = "92fbfdf07fe3200b40e4072addf8eb5ca30b0dfc889ac21b964286889da9bf56"
N = 2**58
D = out.DEN
EPS = 1e-7
SCALE = 10**10


def signs(v):
    z = np.array(v, dtype=object)
    assert z.shape == (2, 2, 27, 2) and z.min() > 0 and z.max() < N
    return (z - N // 2) * (2 * D // N)


def data(w, lab, h):
    # Same denominator, 2^67, for the two apparatuses.
    c = np.stack(
        [signs(w["calibration"][k])[:, h] for k in out.NAMES], axis=-1
    ).reshape(108, 9)
    y = np.stack([signs(v)[:, h] for v in w["unknown"]], axis=-1).reshape(108, 10)
    f = np.stack(
        [out.raw_counts(lab["calibration"][k]) for k in out.NAMES], axis=-1
    ).reshape(52, 9)
    z = np.stack([out.raw_counts(v["field"]) for v in lab["trials"]], axis=-1).reshape(
        52, 10
    )
    return c, y, f, z


def choose(c):
    # Only forward two-pulse calibration rows. No mixed trial or validation.
    d = np.array(c[:50, 1:] - c[:50, :1], float).reshape(25, 2, 8) / D
    options = np.array(list(combinations(range(25), 4)))
    mins = np.linalg.svd(d[options].reshape(-1, 8, 8), compute_uv=False)[:, -1]
    k = int(mins.argmax())
    return options[k], float(mins[k])


def solve(a, y, e, b, t, f):
    # Rounded left inverse with exact integer checks. Compose each requested
    # row before absolute values to preserve cancellations in forecasts.
    u = a[:, 1:] - a[:, :1]
    r = (
        np.rint(np.linalg.inv(np.asarray(u, float) / D) * SCALE)
        .astype(np.int64)
        .astype(object)
    )
    defect = np.eye(8, dtype=int).astype(object) * D * SCALE - r @ u
    gain = float(np.max(np.sum(abs(r), axis=1)) / SCALE)
    loss = float(np.max(np.sum(abs(defect), axis=1)) / (D * SCALE)) + 16 * gain * e
    if loss >= 1:
        raise ValueError("Unresolved aperture")
    dx = y - a[:, :1]

    def project(matrix, tol):
        q = matrix[:, 1:] - matrix[:, :1]
        m = q @ r
        value = np.array((matrix[:, :1] * D * SCALE + m @ dx) / (D**2 * SCALE), float)
        residual = np.array(np.max(abs(q @ defect), axis=1) / (D**2 * SCALE), float)
        cost = np.array(np.sum(abs(m), axis=1) / (D * SCALE), float)
        radius = residual + 2 * e * cost + 2 * tol + 1e-12
        return value, radius

    weights, err = project(np.eye(9, dtype=int).astype(object) * D, 0)
    assert (
        abs(weights.sum(axis=0) - 1).max() < 1e-10
        and np.min(weights + err[:, None]) >= 0
    )
    target, width = project(b, f)
    observed = np.asarray(t, float) / D
    gap = abs(target - observed)
    assert np.all(gap < width[:, None])
    return {
        "inverse_norm": gain,
        "defect_bound": loss,
        "weights": weights.T.tolist(),
        "weight_radius": err.tolist(),
        "forecast": target.T.tolist(),
        "radius": width.tolist(),
        "largest_gap": float(gap.max()),
        "maximum_allowance": float(width.max()),
        "fraction_spent": float((gap / width[:, None]).max()),
        "entries": int(gap.size),
    }


def home(w, lab, h, external):
    c, y, f, z = data(w, lab, h)
    sel, sv = choose(c)
    rows = np.ravel([2 * sel, 2 * sel + 1], order="F")
    late = np.array(external["certificate"]["late"]) + 26
    forward = solve(f[late], z[late], out.EPS, c, y, EPS)
    reverse = solve(c[rows], y[rows], EPS, f, z, out.EPS)
    alpha = np.array([q["late"]["weights"] for q in external["packets"]])
    assert abs(alpha - forward["weights"]).max() < 1e-9
    gap = abs(np.subtract(forward["weights"], reverse["weights"]))
    assert np.all(gap < np.add(forward["weight_radius"], reverse["weight_radius"]))
    # A commuting detector predicts equal responses in both orders.
    pred = np.array(forward["forecast"]).reshape(10, 2, 27, 2)
    values = np.array(y.T, float).reshape(10, 2, 27, 2) / D
    bound = np.array(forward["radius"]).reshape(2, 27, 2)
    separation = abs(pred[:, 0] - values[:, 1]) - bound[0]
    control = np.max(separation, axis=2)
    assert np.min(control[:, sel]) > 0.001
    assert np.min(control[:, 25:]) > 0.001
    return {
        "late_rows": (late - 26).tolist(),
        "pairs": sel.tolist(),
        "least_singular": sv,
        "from_exterior": forward,
        "from_packets": reverse,
        "weight_gap": float(gap.max()),
        "order_control_failures": int((control > 0).sum()),
        "smallest_selected_margin": float(control[:, sel].min()),
        "smallest_triple_margin": float(control[:, 25:].min()),
    }


def make():
    w = read("packet_weyl_signs")
    ext = read("packet_returns")
    ref = read("packet_map")
    assert digest(HERE / "packet_weyl_signs.json") == PIN
    assert (
        w["base"]
        == digest(HERE / "packet_returns.json")
        == ref["inputs"]["packet_returns"]
    )
    assert w["plan"] == digest(HERE / "light_weyl_plan.json")
    assert w["manifest_sha256"] == ext["manifest_sha256"] == ref["manifest_sha256"]
    assert w["trials"] == N and w["labels"] == out.NAMES and w["peak"] < 1
    assert ext["shots"] == out.SHOTS and ext["stops"] == [6, 10]
    records = {
        lab: home(w, ext["labs"][lab], i, ref["homes"][lab])
        for i, lab in enumerate("PW")
    }
    p, q = [records[lab]["from_packets"] for lab in "PW"]
    across = abs(np.subtract(p["weights"], q["weights"]))
    assert np.all(across < np.add(p["weight_radius"], q["weight_radius"]))
    risk = 2 * 19 * 2 * 108 * exp(-N * (2e-8) ** 2 / 2)
    assert risk < 1e-18
    return {
        "manifest_sha256": w["manifest_sha256"],
        "base": w["base"],
        "signs": PIN,
        "sampling": risk,
        "two_home_max": float(across.max()),
        "records": records,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))

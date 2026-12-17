"""Compare the local current forecast with later records from both listeners."""

import json
from math import exp, sqrt

import numpy as np

from . import free_reading as f
from . import joined_motion as joint
from .registration import HERE, digest

TEST = HERE / "free_checks.json"
PAIR_ERR = 0.00071
STATION_ERR = 0.000054


def estimate(g, station, site):
    w = f.mean(site) / g
    m = 8 * (1 - f.mean(station) / g)
    assert g > 0.18 + f.EPS and abs(w).max() < 1.01 and abs(m - 8).max() < 8.01
    assert 16.01 * f.EPS / (g - f.EPS) < STATION_ERR
    assert 2.01 * f.EPS / (g - f.EPS) < f.ERR
    return w, m


def paired(data, g, h):
    # Independent of the predicted currents, station coordinates and clocks.
    s = 8 * (1 - 9 * f.mean(data) / (g * h))
    assert abs(s - 8).max() < 8.1
    assert (72 + 8.1 * (g + h + f.EPS)) * f.EPS / ((g - f.EPS) * (h - f.EPS)) < PAIR_ERR
    table = np.zeros((4, 4))
    for (i, j), z in zip(f.PAIRS, s, strict=True):
        table[i, j] = table[j, i] = z
    half = np.diag(table) / 2
    squares = table - half[:, None] - half
    delta = np.diff(np.eye(4), axis=0)
    gram = -delta @ table @ delta.T / 2
    assert np.max(abs(gram + delta @ squares @ delta.T / 2)) < 1e-12
    eigen = np.linalg.eigvalsh(gram)
    # Each Gram entry uses at most four half errors. Frobenius dominates
    # operator norm. Positive definiteness excludes every planar realization.
    assert eigen[0] - 6 * PAIR_ERR > 0.0099
    assert min(half[1:3]) > 0.45 and max(abs(half[[0, -1]])) < PAIR_ERR / 2
    return s, {
        "copy_squares": s.tolist(),
        "offsets": half.tolist(),
        "squared_distances": squares.tolist(),
        "step_gram": gram.tolist(),
        "eigenvalues": eigen.tolist(),
        "operator_error": 6 * PAIR_ERR,
    }


def largest(v):
    return float(np.linalg.norm(v, axis=1).max())


def make():
    raw = json.loads(TEST.read_bytes())
    first = json.loads(f.RAW.read_bytes())
    plan = json.loads(f.FORECAST.read_bytes())
    assert raw["forecast_sha256"] == digest(f.FORECAST)
    assert plan["currents_sha256"] == digest(f.RAW)
    assert plan["ruler_sha256"] == digest(f.r.PLAN)
    assert plan["manifest_sha256"] == raw["manifest_sha256"]
    for k in (
        "manifest_sha256",
        "registration_sha256",
        "holders",
        "launch",
        "cuts",
        "attempts",
    ):
        assert raw[k] == first[k]
    d = f.src.matrix()
    g, h = [f.mean(raw["receivers"][l]["idle"]) for l in "CD"]
    s, summary = paired(raw["pairs"], g, h)
    groups = {}
    for l in "CD":
        t = raw["receivers"][l]
        z = plan["forecast"][l]
        gain = f.mean(t["idle"])
        w, m = estimate(gain, t["station"], t["site"])
        ids = joint.index(z["anchors"])
        x = joint.points(d, z["anchors"], d)
        assert abs(((x[:, None] - x) ** 2).sum(axis=2) - d).max() < 1e-12
        # Only four questions used, with a different origin for each listener.
        chosen = np.zeros_like(m)
        chosen[:, ids] = m[:, ids]
        p = joint.points(d, z["anchors"], chosen)
        v = np.diff(p, axis=0) / z["interval"]
        site = abs(w - z["site"]).max()
        station = abs(m - z["station"]).max()
        copy = abs(s - z["copy"]).max()
        assert site < 25 * f.ERR
        # Each current error changes two site entries. The forecast
        # error in each cut has l1 norm at most 48 times the edge error.
        a = 48 * f.ERR
        assert station < 16 * a + STATION_ERR
        assert copy < 16 * a * (2.4 + a) + PAIR_ERR
        assert abs(gain - z["gain"]) < 2 * f.EPS
        assert largest(p - z["centres"]) < 24 * f.ERR + sqrt(3) * STATION_ERR / sqrt(
            1 - 2 * f.r.Q
        )
        assert np.linalg.svd(np.diff(p, axis=0), compute_uv=False)[-1] > 0.118
        groups[l] = {
            "max_site_error": site,
            "max_station_error": station,
            "max_copy_error": copy,
            "positions": p.tolist(),
            "velocities": v.tolist(),
            "max_position_error": largest(p - z["centres"]),
            "max_velocity_error": largest(v - z["velocities"]),
        }
    u, b = joint.align(*(joint.points(d, f.src.ANCHORS[l], d) for l in "DC"))
    dc, dd = [groups[l] for l in "CD"]
    dp = largest(np.array(dd["positions"]) @ u + b - dc["positions"])
    dv = largest(np.array(dd["velocities"]) @ u - dc["velocities"])
    assert dp < 0.0006 and dv < 0.004
    control = raw["unfiltered_D"]
    direct = f.mean(control["C_at_16"]) / f.mean(control["idle"])
    assert f.mean(control["idle"]) > 0.34 and 0.719 < direct < 0.720
    filtered = f.mean(raw["receivers"]["D"]["site"][-1][2]) / h
    assert abs(filtered - 1) < f.ERR
    prob = 2 * 256 * exp(-f.N * (f.EPS - 1e-10) ** 2 / 2)
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "forecast_sha256": digest(f.FORECAST),
        "checks_sha256": digest(TEST),
        "trial_failure_bound": prob,
        "comparisons": groups,
        "pair_only": summary,
        "D_to_C": {
            "orthogonal": u.tolist(),
            "translation": b.tolist(),
            "max_position_difference": dp,
            "max_velocity_difference": dv,
        },
        "last_C_weight_at_D": [filtered, direct],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

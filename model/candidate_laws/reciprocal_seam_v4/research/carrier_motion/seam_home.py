"""Infer a trajectory from eight local sign means. Count data are opened last."""

import json
from math import sqrt

import numpy as np

from . import seam_count as counts
from .registration import HERE, digest

RAW = HERE / "seam_home_signs.json"


def coefficient(t, x, y, odd, dt, dx):
    u = 1.25 + 1j * t
    s = u * u + x * x + y * y
    radius = np.hypot(x, y)
    ds = (2 * abs(u) + dt) * dt + (2 * radius + dx) * dx
    # Matrix error per row including the factor 2 for a real reading.
    m = abs(s)
    assert m > ds
    e1 = ds / (m * (m - ds))
    e2 = e1 * (1 / m + 1 / (m - ds))
    f = 4j * sqrt(2)
    if odd:
        vec = np.array([0, 0, 0, f / s**2])
        allowance = 2 * abs(f) * e2
    else:
        vec = np.array([2 / s, f * x / s**2, f * y / s**2, 0])
        allowance = 4 * e1 + 2 * abs(f) * (radius * e2 + dx / (m - ds) ** 2)
    assert 2 * np.linalg.norm(vec) + allowance < 5
    return 2 * np.r_[vec.real, -vec.imag], float(allowance)


def infer(home, readings, n, cal):
    chart = cal["reports"][home]
    timer = chart["clock_leads"]["L"]
    origin = chart["points_before_sign"]["L"][0]
    t0 = sum(timer) / 2
    d = sum(origin) / 2
    matrix = []
    error = []
    y = []
    for r in readings:
        sx, sy = r["offset"]
        odd = r["power"] == 4
        row, cost = coefficient(
            r["mark"] / 128 + t0,
            sx - d,
            sy,
            odd,
            (timer[1] - timer[0]) / 2,
            (origin[1] - origin[0]) / 2,
        )
        matrix.append(row)
        # Plus frequency allowance 6e-7. Visibility at least exp(-1/4).
        a = (2 * np.array(r["plus"]) / n - 1) * np.exp((32 if odd else 4) / 128)
        assert max(abs(a)) < 0.6
        y.append(8 * np.arcsin(a))
        error.append(cost + 1.6e-5)
    left = np.linalg.inv(matrix)
    drift = np.linalg.norm(left @ matrix - np.eye(8), axis=1) + 1e-11
    vector = left @ np.stack(y)
    delta = abs(left) @ error + drift
    col = (vector[:4] + 1j * vector[4:]).T
    a, b = col[:, :1], col[:, 1:]
    ea = np.linalg.norm(delta[[0, 4]])
    eb = np.linalg.norm(np.delete(delta, [0, 4]))
    z = sqrt(2) * a.conj() * b / (1 + np.sum(abs(b) ** 2, axis=1, keepdims=True))
    bound = sqrt(2) * (ea + eb + ea * eb) + (2 * eb + eb**2) / 2
    return {
        "inverse_infinity": float(np.linalg.norm(left, np.inf)),
        "error_norm": float(bound),
        "initial_offsets": (-z.imag).tolist(),
        "velocities": z.real.tolist(),
        "origin": [d, 0.0, 0.0],
    }


def score(home, solution, probes, n):
    dt, _ = counts.calibration(home)
    vmax = 0.0
    excluded = 0
    total = 0
    tight = 0.0
    for record in probes:
        t = record["mark_128"] / 128 + dt
        axis = np.asarray(record["axis"]) / np.linalg.norm(record["axis"])
        i, r = counts.row(t)
        u = np.array(solution["initial_offsets"])
        v = np.array(solution["velocities"])
        forecast = (i * u + r * v) @ axis
        obs, h = counts.census(record, n)
        limit = (abs(i) + abs(r)) * solution["error_norm"] + 2 * counts.EPS / h + 1.1e-5
        if np.any(abs(forecast - obs) > limit):
            raise ValueError("held position detector disagrees")
        vmax = max(vmax, float(np.max(abs(forecast - obs))))
        tight = max(tight, float(max(limit)))
        bad = (i * u + r * v) @ (axis * np.array([1, 1, -1]))
        excluded += int(sum(abs(bad - obs) > limit))
        total += len(h)
    return {
        "comparisons": total,
        "max_abs_error": vmax,
        "max_allowance": tight,
        "wrong_normal_rejected": excluded,
    }


def make():
    source = json.loads(RAW.read_bytes())
    clock = json.loads(counts.RULER.read_bytes())
    estimates = {
        k: infer(k, r, source["shots"], clock) for k, r in source["readings"].items()
    }
    # These comparison results take no part in the inversions.
    probes = json.loads(counts.DATA.read_bytes())
    checks = {
        k: score(k, estimates[k], p, probes["shots"])
        for k, p in probes["panels"].items()
    }
    return {
        "inputs": {x.name: digest(x) for x in (RAW, counts.RULER, counts.DATA)},
        "detector": "Three plane squares and one fourth at each of two marks.",
        "teams": estimates,
        "consensus": counts.compare(estimates),
        "held_detector": checks,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))

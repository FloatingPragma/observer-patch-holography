"""Reconstruct material occupancy and two signed field transitions from pilot transfers."""

import json
from math import exp, pi

import numpy as np
from scipy.special import j0

from .light_wait import times
from .outer_check import read
from .registration import HERE, digest

PIN = "bd1107f1df3db5cd01a7fbc107e202d74e0240266b154d7e45c96d0a11a6462f"
N = 2**70
B = np.arange(1, 23) / 2
SQUARE = 8e-9
FOURTH = 2.2e-8


def pair(z):
    return [float(z.real), float(z.imag)]


def observe(shot):
    a = np.asarray(shot, object)
    assert a.min() >= 0 and a.max() <= N
    return np.asarray(a - N // 2, float) * (2 / N)


def moments(data, r):
    a = np.asarray(data, object)
    assert (
        a.shape[-2:] == (22, 2) and a.min() >= 0 and np.max(a.sum(axis=(-2, -1))) <= N
    )
    gain = np.maximum({1: 0, 2: 1, 4: 6}[r], B**r)
    return np.asarray((a[..., 0] - a[..., 1]) @ gain / N, float)


def series(limit=24):
    g = pi / 4
    u, w = np.polynomial.legendre.leggauss(limit)
    x = (u + 1) / 2
    weight = 1j * g * np.exp(-1j * g) * w * j0(2 * g * np.sqrt(x * (1 - x))) / 2
    return x, weight


def predict(a, b, r, linear, degree=24):
    if not (
        0.96 < min(abs(a), abs(b), abs(r)) and max(abs(a), abs(b), abs(r)) < 1.000001
    ):
        raise ValueError("Missing transfer pilot")
    assert abs(np.angle(b / a)) < 0.15 and abs(np.angle(r)) < 0.15
    t, c = series(degree)
    d = -np.log(abs(r))
    # Transfer at the start (b) or the close (a) of visit one.
    overlap = a * np.exp(t * np.log(b / a) + d * t * (1 - t))
    v = t[None, :] - t[:, None]
    kernel = np.exp(-d * v**2 + 1j * np.angle(r) * v)
    prob = (c.conj() @ kernel @ c).real
    early, late = linear[1] / b, linear[0] / a
    scalar = t * early + (1 - t) * late
    assert np.max(abs(scalar)) < 0.1
    amp = overlap @ c
    square = (c * overlap) @ scalar**2
    fourth = (c * overlap) @ scalar**4
    return float(prob), amp, square, fourth


def readout(e):
    v = moments(e["calibration"], 2)
    assert 0.1 < float(v) < 0.91
    data = np.asarray(e["signs"], object)
    a = np.vstack([moments(data[:2], 1), moments(data[2:4], 2), moments(data[4:], 4)])
    return a[:, 0] + 1j * a[:, 1]


def analyse(record):
    z = observe(record["overlaps"])
    a, b, active, r = z[:, 0] + 1j * z[:, 1]
    pop = record["occupancy"] / N
    row = {}
    for home, eye in zip("PW", record["eyes"], strict=True):
        observed = readout(eye)
        p, k, s, f = predict(a, b, r, observed[:2])
        assert abs(p - pop) < 3e-9 and abs(k - active) < 4e-9
        y, ys, w, ws = observed[2:]
        assert abs(y - s) < SQUARE and abs(w - f) < FOURTH
        assert abs(ys) < SQUARE and abs(ws) < FOURTH
        assert abs(y) > 2 * SQUARE
        # A single effective coherent displacement would obey kw = y^2.
        residual = w * active - y**2
        eps = (
            FOURTH * (abs(active) + 4e-9)
            + 4e-9 * abs(w)
            + SQUARE * (2 * abs(y) + SQUARE)
        )
        row[home] = {
            "linear": [pair(j) for j in observed[:2]],
            "second": pair(y),
            "fourth": pair(w),
            "forecast": [pair(s), pair(f)],
            "gap": [float(abs(y - s)), float(abs(w - f))],
            "dephased": [float(abs(ys)), float(abs(ws))],
            "single_gap": float(abs(residual)),
            "single_error": float(eps),
            "quadrature": float((w * y.conjugate()).imag),
            "quadrature_radius": float(FOURTH * abs(y) + SQUARE * (abs(w) + FOURTH)),
            "relative": pair(w / y),
        }
    return {
        "predicted_probability": p,
        "observed_probability": pop,
        "overlap": pair(active),
        "predicted_overlap": pair(k),
        "early_late": pair(r),
        "homes": row,
    }


def position(n, trial, home, clock):
    ref = home["packets"][trial]
    assert ref["late"]["weights"][0] > 0.9999
    assert abs(n - ref["prob"][1][1]) < ref["site_error"][1][1] + 3e-9
    vector = np.subtract(*home["positions"][1::-1])
    centre = np.diff(np.asarray(ref["positions"][:2]), axis=0)[0]
    assert np.linalg.norm(vector * n - centre) < 0.0001
    return {
        "link": vector.tolist(),
        "first_displacement": (vector * n).tolist(),
        "length_per_idle": [
            (n - 3e-9) / clock["idle"][1],
            (n + 3e-9) / clock["idle"][0],
        ],
    }


def make():
    data = read("wick_motion_signs")
    assert digest(HERE / "wick_motion_signs.json") == PIN
    assert digest(HERE / "packet_returns.json") == data["source"]
    assert digest(HERE / "inner_pilots.json") == data["pilot"]
    assert data["trials"] == N and data["trial"] == 3
    answers = [analyse(z) for z in data["records"]]
    p = answers[0]["predicted_probability"]
    prior = read("packet_map")
    sites = read("packet_sites")
    pos = sites["records"][data["trial"]]
    occupancy = np.asarray(pos)[:, 1:, 1] / sites["trials"]
    assert np.max(abs(occupancy - p)) < 4.1e-7
    clocks = {h: times(q) for h, q in data["clocks"].items()}
    assert all(m["stops"] == [1, 2, 3, 4, 5] for m in clocks.values())
    motion = {h: position(p, data["trial"], prior["homes"][h], clocks[h]) for h in "PW"}
    rows = [y for q in answers for y in q["homes"].values()]
    peak = np.max([v["gap"] for v in rows], axis=0)
    separate = sum(v["single_gap"] > v["single_error"] for v in rows)
    resolved = sum(abs(complex(*v["fourth"])) > FOURTH for v in rows)
    pattern = []
    for q in answers:
        signs = []
        for h in "PW":
            m = q["homes"][h]
            v, err = m["quadrature"], m["quadrature_radius"]
            signs.append(int(v > err) - int(v < -err))
        pattern.append(signs)
    assert pattern[1:] == [[-1, -1], [1, 1], [1, 1], [-1, -1]]
    risk = 0.0
    for count, bound, var, eps in [
        (55, 2, 1, 4e-10),
        (40, 11, 4, 1e-9),
        (50, 121, 13, 2e-9),
        (40, 14641, 754, 1.3e-8),
    ]:
        risk += 2 * count * exp(-N * eps**2 / (2 * (var + 2 * bound * eps / 3)))
    return {
        "quadrature_signs": pattern,
        "manifest_sha256": data["manifest_sha256"],
        "source_sha256": PIN,
        "clocks": clocks,
        "motion": motion,
        "probability": p,
        "population_gap": float(np.max(abs(occupancy - p))),
        "resolved_fourth": resolved,
        "rejected_single": separate,
        "peak_gap": peak.tolist(),
        "risk": risk,
        "records": answers,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":"), allow_nan=False))

"""Infer the station map from remote field bits and predict unprobed motion.

Only the selected receiver marginal enters each reconstruction. The phase
branch comes from the v4 exchange. Its two coefficients come from counts.
No vertex table, colour projectors, programmed distances or field solver.
"""

import json
from itertools import combinations
from math import acos, atanh, cos, exp, sin, sqrt

import numpy as np

from . import beacon_source as src
from . import spoke_range
from .registration import HERE, digest

RAW = HERE / "beacon_calibration.json"
PLAN = HERE / "beacon_forecast.json"
M = src.LABELS
READERS = "HR"
ORDERS = {"H": "PKVW", "R": "WVPK"}
N = 2**46
EPS = 6e-7
SQUARE = 0.0008
STOPS = 15


def read(panel, receiver):
    rows = {}
    for label in ("equal", "opposite", "plus", "minus"):
        a = np.array(panel["joint"][label])
        assert a.shape == (2, 2) and a.sum() == N and a.min() >= 0
        rows[label] = a.sum(axis=1 - READERS.index(receiver))[1] / N
    idle = rows["equal"] - rows["opposite"]
    if abs(idle) <= 2 * EPS:
        return {"reference": idle, "square": None}
    ratio = (rows["plus"] - rows["minus"]) / idle
    error = 3.75 * (1 + abs(ratio)) * 2 * EPS / (abs(idle) - 2 * EPS)
    assert abs(idle) > 0.00778 and error < SQUARE
    return {
        "reference": idle,
        "ratio": ratio,
        "square": 2.25 - 3.75 * ratio,
        "error": error,
    }


def survey(raw, receiver):
    d = np.zeros((4, 4))
    entries = {}
    for i, j in combinations(range(4), 2):
        name = M[i] + M[j]
        panel = raw["joint_reports"][name]
        assert panel["stop"] == (5 if name == "PK" else 4)
        entries[name] = read(panel, receiver)
        d[i, j] = d[j, i] = entries[name]["square"]
    controls = {k: read(p, receiver) for k, p in raw["controls"].items()}
    assert controls["too_early"]["square"] is None
    assert abs(controls["turn_K_back"]["square"] - entries["KV"]["square"]) > 1.7
    g = spoke_range.gram(d)
    least = np.linalg.eigvalsh(g)[0]
    assert least - 4 * SQUARE > 0.102
    for i, j in combinations(range(4), 2):
        flat = spoke_range.fold(d, i, j)
        squares = ((flat[:, None] - flat) ** 2).sum(axis=2)
        assert abs(squares[i, j] - d[i, j]) > SQUARE
        squares[i, j] = squares[j, i] = d[i, j]
        assert abs(squares - d).max() < 1e-12
    ids = [M.index(l) for l in ORDERS[receiver]]
    pos = np.zeros((4, 3))
    pos[ids[1:]] = np.linalg.cholesky(spoke_range.gram(d[np.ix_(ids, ids)]))
    assert abs(((pos[:, None] - pos) ** 2).sum(axis=2) - d).max() < 1e-12
    return {
        "entries": entries,
        "squares": d.tolist(),
        "positions": pos.tolist(),
        "least_eigenvalue": least,
        "controls": controls,
    }


def clock(counts):
    # For a two-site orbit x and y are one- and two-visit transfer frequencies.
    x, y, z = np.array(counts) / N
    c = y / (2 * x) - 1
    h = sqrt(1 - 2 * x / (1 - c))
    a = acos(c) / 2
    g, d = a * sqrt(1 - h * h), a * h
    length = a / atanh(h)
    lo = (y - EPS) / (2 * (x + EPS)) - 1
    hi = (y + EPS) / (2 * (x - EPS)) - 1
    assert -0.002 < lo < hi < 0
    h_lo = sqrt(1 - 2 * (x + EPS) / (1 - hi))
    h_hi = sqrt(1 - 2 * (x - EPS) / (1 - lo))
    assert 0 < h_lo < h_hi < 1
    a_lo, a_hi = acos(hi) / 2, acos(lo) / 2
    g_lo, g_hi = a_lo * sqrt(1 - h_hi * h_hi), a_hi * sqrt(1 - h_lo * h_lo)
    d_lo, d_hi = a_lo * h_lo, a_hi * h_hi
    error = 2 * (max(g - g_lo, g_hi - g) + max(d - d_lo, d_hi - d))
    assert error < 6e-5
    bounds = [a_lo / atanh(h_hi), a_hi / atanh(h_lo)]
    assert 16.66 < bounds[0] < length < bounds[1] < 16.7
    # The third setting only checks the recurrence.
    predicted = x * (1 + 2 * c) ** 2
    assert (x - EPS) * (1 + 2 * lo) ** 2 - EPS < z < (x + EPS) * (1 + 2 * hi) ** 2 + EPS
    return {
        "one": x,
        "two": y,
        "third_difference": z - predicted,
        "cosine": c,
        "axis_component": h,
        "coupling": g,
        "detuning": d,
        "interval": length,
        "interval_bounds": bounds,
        "gate_error": error,
    }


def predict(clocks):
    # The inactive alternatives have the same price as the occupied leaf.
    # Divide out that common phase. No off-diagonal measurement enters here.
    psi = np.eye(4, dtype=complex)[0]
    watched = np.eye(4)[0]
    free = [abs(psi) ** 2]
    measured = [watched.copy()]
    for k in range(STOPS):
        j = 1 + k % 3
        p = clocks[M[j]]
        g, d = p["coupling"], p["detuning"]
        a = np.hypot(g, d)
        op = np.exp(-1j * (g - d)) * (
            cos(a) * np.eye(2) + 1j * sin(a) * np.array([[d, g], [g, -d]]) / a
        )
        psi[[0, j]] = op @ psi[[0, j]]
        watched[[0, j]] = abs(op) ** 2 @ watched[[0, j]]
        free.append(abs(psi) ** 2)
        measured.append(watched.copy())
    return {
        "unprobed": np.array(free).tolist(),
        "monitored": np.array(measured).tolist(),
    }


def make():
    source = src.read()
    raw = json.loads(RAW.read_bytes())
    assert raw["trials"] == N and raw["registration_sha256"] == digest(src.FILE)
    for k in ("manifest_sha256", "names", "receivers"):
        assert raw[k] == source[k]
    out = {}
    for i, l in enumerate(READERS):
        clocks = {a: clock(raw["pair_changes"][a][i]) for a in M[1:]}
        out[l] = {**survey(raw, l), "clock": clocks, **predict(clocks)}
    # 64 remote marginal probabilities and 18 clock frequencies.
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "calibration_sha256": digest(RAW),
        "sampling_bound": 164 * exp(-2 * N * (EPS - 1e-10) ** 2),
        "forecasts": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

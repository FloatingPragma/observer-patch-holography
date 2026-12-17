"""Infer the G A B J boundary area from six binary-channel capacity curvatures."""

import json
from itertools import combinations
from math import log, sqrt

import numpy as np

from .rail_modes import units
from .rail_motion import read
from .registration import HERE, digest

# Use A as vertex zero. The other three directions have negative mutual dots.
ORDER = [1, 0, 2, 7]
PAIRS = list(combinations(range(4), 2))
FACTOR = 300
PAD = 1e-10


def area(D):
    return sum(
        sqrt(4 * D[i, j] * D[i, k] - (D[i, j] + D[i, k] - D[j, k]) ** 2) / 4
        for i, j, k in combinations(range(4), 3)
    )


def gram(D):
    return (D[0, 1:, None] + D[0, None, 1:] - D[1:, 1:]) / 2


def volume(D):
    return sqrt(np.linalg.det(gram(D))) / 6


def bounds(D, eps):
    low, high = D - eps, D + eps
    A, B = 0.0, 0.0
    for i, j, k in combinations(range(4), 3):
        x = low[i, j] + low[i, k] - high[j, k]
        y = high[i, j] + high[i, k] - low[j, k]
        near = 0.0 if x <= 0 <= y else min(abs(x), abs(y))
        A += sqrt(4 * low[i, j] * low[i, k] - max(abs(x), abs(y)) ** 2) / 4
        B += sqrt(4 * high[i, j] * high[i, k] - near**2) / 4
    # Off-diagonal entries remain negative and the lower corner is strictly
    # diagonally dominant. All cofactors are positive throughout the box.
    l, u = D.copy(), D.copy()
    for i, j in PAIRS:
        amount = eps if i == 0 else -eps
        l[i, j] = l[j, i] = D[i, j] - amount
        u[i, j] = u[j, i] = D[i, j] + amount
    if not np.all(gram(u)[np.triu_indices(3, 1)] < 0) or min(gram(l).sum(1)) <= 1e-8:
        raise ValueError("Range box does not certify the required signs and volume")
    v, w = volume(l), volume(u)
    return {
        "area": [A - PAD, B + PAD],
        "volume": [v - PAD, w + PAD],
        "shape": [A / w ** (2 / 3) - PAD, B / v ** (2 / 3) + PAD],
    }


def receive(row, shots, eps):
    # A paired product has mean J = 8 lim C(t)/t². No site coordinates enter.
    raw = np.zeros((11, 11))
    i, j = np.triu_indices(11, 1)
    raw[i, j] = 2 * np.array(row["ranges"]) / shots - 1
    J = (raw + raw.T)[np.ix_(ORDER, ORDER)]
    D = FACTOR * J
    out = bounds(D, FACTOR * eps)
    return {
        "capacity_curvatures": [float(J[i, j]) for i, j in PAIRS],
        "area": area(D),
        "volume": volume(D),
        "shape": area(D) / volume(D) ** (2 / 3),
        "bounds": out,
    }


def make():
    d = read("rail_dials")
    n = read("rail_nature")
    rec = read("rail_reconstruction")
    assert rec["inputs"]["rail_dials.json"] == digest(HERE / "rail_dials.json")
    assert rec["source"] == n["source"]
    eps = units(d)[1]
    panels = {h: receive(d["panels"]["outward"][h], d["shots"], eps) for h in "PQ"}
    # Open the separate trit calibration only for independent comparison.
    X = np.array(rec["survey"]["positions"])[ORDER]
    held_A = sum(
        np.linalg.norm(np.cross(X[j] - X[i], X[k] - X[i])) / 2
        for i, j, k in combinations(range(4), 3)
    )
    held_V = abs(np.linalg.det(X[1:] - X[0])) / 6
    held = {
        "area": float(held_A),
        "volume": float(held_V),
        "shape": float(held_A / held_V ** (2 / 3)),
    }
    # Competing determinant-one conversion from the very same material frame.
    moved = X @ np.diag([2, 0.5, 1])
    moved_area = sum(
        np.linalg.norm(np.cross(moved[j] - moved[i], moved[k] - moved[i])) / 2
        for i, j, k in combinations(range(4), 3)
    )
    assert abs(abs(np.linalg.det(moved[1:] - moved[0])) / 6 - held_V) < 1e-12
    clock = read("rail_proper")
    assert clock["source"] == rec["source"]
    for h, p in panels.items():
        # A held comparison from the same G. C and K give the same guided
        # delay, so even a nonlinear single-valued range rule fails.
        echoes = clock["panels"][h]["circuits"]["from_G"]
        assert echoes["C"]["return"] == echoes["K"]["return"] == 4
        counts = np.array(d["panels"]["outward"][h]["ranges"])
        r = FACTOR * (2 * counts[[2, 7]] / d["shots"] - 1)
        gap = sqrt(r[0] - FACTOR * eps) - sqrt(r[1] + FACTOR * eps)
        assert gap > 0.62
        p["same_delay_range_gap"] = gap
        for name, m in held.items():
            lo, hi = p["bounds"][name]
            assert lo <= m <= hi
        occ = n["capacity"][h]
        q = occ["report"][-1]
        m0 = m1 = 7
        q0 = 7 / 11
        total = q0 * log(m0) - q * log(m1)
        mix = (q0 - q) * log(m0)
        fixed = q * log(m0 / m1)
        assert abs(total - mix - fixed) < 1e-14
        assert occ["exterior_loss_nats"][0] < mix < occ["exterior_loss_nats"][1]
        p["log_exterior_drop"] = total
        p["reweighting_only"] = mix
        p["fixed_mix_loss"] = fixed
    return {
        "scope": "2a to conditional 2b. Sharp binary input channel at a fixed tetrahedron. The proper-area formula assumes the physical metric is a common multiple of the measured ruler on this region. No assumption of a horizon entropy law.",
        "source": rec["source"],
        "inputs": {
            f + ".json": digest(HERE / (f + ".json"))
            for f in ("rail_dials", "rail_reconstruction", "rail_nature", "rail_proper")
        },
        "edges": ["AGBJ"[i] + "AGBJ"[j] for i, j in PAIRS],
        "absolute_error": eps,
        "panels": panels,
        "held": held,
        "anisotropic_shape_at_equal_volume": float(moved_area / held_V ** (2 / 3)),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

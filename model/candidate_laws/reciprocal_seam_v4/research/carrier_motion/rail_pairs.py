"""Test the predicted complex response against two sign measurements at a time."""

import json
from itertools import combinations
from math import log, sqrt

import numpy as np

from .rail_transfer import SITES, predict, read, unpack
from .registration import HERE, digest

RISK = 0.0005
PAIRS = list(combinations(range(4), 2))


def observations(panel, shots):
    s = 2 * np.asarray(panel["single"]) / shots - 1
    y = 2 * np.asarray(panel["joint"]) / shots - 1
    v = y[..., 0] + 1j * y[..., 1]
    return np.column_stack(
        [(v[:, k] + 1 - s[:, i] - s[:, j]) / 4 for k, (i, j) in enumerate(PAIRS)]
    )


def intervals(K, err):
    a = abs(K)
    if min(a) <= err:
        raise ValueError("Unresolved return")

    def cross(i, j, sgn):
        lo, hi = a - sgn * err, a + sgn * err
        return sqrt(hi[0] * hi[5] / (lo[i] * lo[j]))

    D = [cross(1, 4, s) for s in (-1, 1)]
    wanted = [1 + cross(2, 3, s) for s in (-1, 1)]
    margin = max(D[0] - wanted[1], wanted[0] - D[1])
    loop = -K[0] * K[3] * K[1].conj()
    angular = abs(np.angle(loop)) - np.arcsin(err / a[[0, 3, 1]]).sum()
    return {
        "D": D,
        "required": wanted,
        "magnitude_gap": margin,
        "phase_gap": float(angular),
    }


def direct(U, stops):
    # Ordered correlations for the reference input at G. The common output
    # phase and each home phase cancel. The gate is supplied by inference.
    y = [predict(U, n) for n in stops]
    return np.column_stack(
        [
            y[j].conj() * np.diag(np.linalg.matrix_power(U, stops[j] - stops[i])) * y[i]
            for i, j in PAIRS
        ]
    )


def make():
    raw = read("rail_pair_signs")
    transfer = read("rail_transfer")
    assert raw["signals_sha256"] == digest(HERE / "rail_signals.json")
    assert all(raw[key] == transfer["source"][key] for key in transfer["source"])
    sign = sqrt(2 * log(2 * 2 * 11 * 16 / RISK) / raw["shots"]) + 2e-11
    Kerror = sign * (sqrt(2) + 2) / 4
    out = {}
    obs = {}
    for h, y in raw["panels"].items():
        d = transfer["panels"][h]
        K = observations(y, raw["shots"])
        obs[h] = K
        expected = direct(unpack(d["operator"]), raw["marks"])
        delta = abs(expected - K)
        allow = (
            np.array([2 * raw["marks"][j] * d["operator_error"] for _, j in PAIRS])
            + Kerror
        )
        assert (delta < allow).all()
        rows = {
            name: intervals(row, Kerror) for name, row in zip(SITES, K, strict=True)
        }
        assert all(
            row["magnitude_gap"] > 0 and row["phase_gap"] > 0 for row in rows.values()
        )
        out[h] = {
            "max_error": float(delta.max()),
            "max_allowance": float(allow.max()),
            "min_magnitude": float(abs(K).min()),
            "smallest_gap": min(r["magnitude_gap"] for r in rows.values()),
            "smallest_phase_gap": min(r["phase_gap"] for r in rows.values()),
            "sites": rows,
        }
    agreement = float(abs(obs["P"] - obs["Q"]).max())
    assert agreement < 2 * Kerror
    return {
        "scope": "2a to 2b. Sign challenges on the unmarked positive at G. Test of a point colour response as the optical current.",
        "source": transfer["source"],
        "inputs": {
            f: digest(HERE / f) for f in ["rail_transfer.json", "rail_pair_signs.json"]
        },
        "marks": raw["marks"],
        "sampling_failure": RISK,
        "sign_radius": sign,
        "correlation_radius": Kerror,
        "panel_difference": agreement,
        "panels": out,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

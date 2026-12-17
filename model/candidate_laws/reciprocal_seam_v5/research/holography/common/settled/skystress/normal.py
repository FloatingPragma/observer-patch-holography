"""Calibrating the BD action on the sky guide, with a separate equal-cell survey."""

import argparse
import json
from math import asin, log, pi, sqrt, tanh
from pathlib import Path

import numpy as np

from ..sky import sky

HERE = Path(__file__).resolve().parent
K = pi / 4
GAP = log(2)
N = 1 << 20
SEED = 202612171231


def filter_bank(selected):
    # One clean helper per query. A pass accepts iff H stayed vacant.
    m = sky.ROOT.copy()
    counts = np.zeros(6, int)
    for site in range(4):
        route = tuple(j for j in range(site, 3) for _ in (0, 1))
        word = route + (3,) * (3 if site in selected else 1) + route[::-1]
        m = sky.product(word) @ m
        m[4:] = 0
        for u in word:
            counts[u : u + 2] += 1
    assert np.allclose(
        m[:, :4].conj().T @ m[:, :4], 0.5 * np.eye(4), rtol=0, atol=1e-12
    )
    return m, counts


def compare():
    data = []
    U, V = sky.pulses()[:2]
    assert abs(abs(U[1, 0]) ** 2 - 0.5) < 1e-13
    assert abs(abs((U @ V @ U)[1, 1]) ** 2 - 0.125) < 1e-13
    for u in sky.pulses():
        assert np.max(abs(u.sum(axis=0) - u.sum(axis=0)[0])) < 1e-12
    plus, _ = filter_bank([0, 1])
    Z, c = filter_bank([0])
    for k in [0, 1]:
        Q, d = filter_bank([k])
        m = U @ Q @ Q @ U @ Z @ Z
        target = np.diag([(-1j if k == 0 else 1j)] * 2 + [1, 1])
        assert np.max(abs(m[:4, :4] / m[2, 2] - target)) < 1e-12
        assert abs(abs(m[2, 2]) ** 2 - 1 / 16) < 1e-13
        # B-terminal calibration. Split BA, apply a fixed phase analyzer, recombine.
        v = V @ plus @ m @ V @ sky.ROOT[:, 1]
        assert abs(np.vdot(v, v) - 1 / 32) < 1e-13
        assert abs(abs(v[2]) ** 2 * 32 - (1 - k)) < 1e-13
        data.append(
            {
                "relative_phase_over_pi": k - 0.5,
                "visits": (2 * c + 2 * d + [2, 2, 0, 0, 0, 0]).tolist(),
                "A_hit_per_B": (1 - k) / 32,
            }
        )
    assert data[0]["visits"] == data[1]["visits"]
    assert np.isclose(abs((U @ U)[0, 1]) ** 2, 1)
    return data


def phi(R):
    return R**2 - 1.5 * sqrt(1 - R * R) / R * (asin(R) - R * sqrt(1 - R * R))


def kernel(r, R):
    return np.maximum(0, 1 - sqrt(1 - R * R) / np.sqrt(1 - r * r)) / R


def bank():
    rng = np.random.default_rng(SEED)
    # The primary has two sharp BD starts, both give the measured transfer.
    pulse = sky.pulses()[0]
    hop = np.array([abs(pulse[1, 0]) ** 2, abs(pulse[0, 1]) ** 2, 0, 0])
    u = rng.random(N)
    loc = rng.random(N)
    lane = rng.integers(0, 2, N)
    compare = rng.random(N)

    def outcome(p):
        return compare < hop[lane + 2 * (loc >= p)]

    delta = 4 * (outcome(0.75).astype(int) - outcome(0.25))
    # For each record the statistic is in [0,4] by the shared uniform thresholds.
    error = sqrt(8 * log(16e6) / N)
    panels = []
    for R in [0.4, 0.6, 0.8, 0.95]:
        affine = float(np.mean(delta * kernel(np.cbrt(u), R)))
        control = float(np.mean(delta * kernel(u, R)))
        pred = phi(R)
        assert abs(affine - pred) < error and control - pred > error
        panels.append(
            {"r": R, "predicted": pred, "affine": affine, "uniform_radius": control}
        )
    return {"settings": N, "seed": SEED, "joint_error": error, "panels": panels}


def calibration():
    # Sharp reference is (vacant, B, D)=(1/2,1/4,1/4).
    tau = 2 * pi * K / GAP
    density = 3 * GAP / (8 * pi * pi)
    assert abs(3 * K / (4 * pi * tau) - density) < 1e-15
    spectrum = np.exp(-np.array([0, 0, 2 * K]) * 2 * pi / tau)
    spectrum /= sum(spectrum)
    assert np.max(abs(spectrum - [4 / 9, 4 / 9, 1 / 9])) < 1e-13
    return {
        "single_tau_over_a": tau,
        "compound_duration_over_a": 2 * tau,
        "echo_turnaround_r_for_compound": tanh(tau),
        "a4_density_slope": density,
        "absolute_fixed_duration_factor": 2.5,
        "absolute_local_modular_factor": 3 - 2 / GAP,
        "required_log_duration_slope": 3,
        "local_modular_log_duration_slope": -1 + 4 / GAP,
        "raw_exchange_Gibbs_vac_plus_minus": spectrum.tolist(),
        "stress_at_speed_three_fifths_vac_dust_radiation": [
            (1 + w * 0.36) / 0.64 for w in [-1, 0, 1 / 3]
        ],
    }


def render():
    data = sky.registration()
    return (
        json.dumps(
            {
                "manifest": data["manifest"],
                "sites": data["extract"],
                "BD_phase_checks": compare(),
                "calibration": calibration(),
                "radial_survey": bank(),
            },
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    path = HERE / "readings.json"
    text = render()
    if cli.parse_args().write:
        path.write_text(text)
    assert text == path.read_text()
    print("Verified pulse, local appointment control and equal-cell comparison.")

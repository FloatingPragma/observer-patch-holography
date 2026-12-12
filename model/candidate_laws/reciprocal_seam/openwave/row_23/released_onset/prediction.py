"""Use only isolated one-tick phases and independently calibrated free optical waves."""

from hashlib import sha256
from pathlib import Path
import json

import numpy as np

HERE = Path(__file__).resolve().parent
PAIR = HERE.parent / "pair_response"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
N = 1024
TIMES = np.arange(N + 1)
RATES = [1 / 64, 1 / 32, 0.04, 0.067, 0.08, 0.12]


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def calibrate():
    source = PAIR / "readings.json"
    chart = PAIR / "modes.json"
    bank, lights = (json.loads(p.read_bytes()) for p in (source, chart))
    assert digest(source) == lights["readings_sha256"]
    assert bank["manifest_sha256"] == MANIFEST
    contacts = bank["pairs"]
    assert [p["owners"] for p in contacts] == [[1, 3], [10, 11], [25, 66]]
    assert all(p["displacement"] == 3 for p in contacts)
    x, y = (2 * np.array(bank["first_tick_isolated"]) / bank["divisions"] - 1).T
    angles = np.arctan2(y, x)
    np.testing.assert_allclose(angles, angles[0], atol=1e-10, rtol=0)
    theta = angles[0]  # The other two first-tick readings only check this choice.
    amp = np.array([m["amplitudes"] for m in lights["modes"]])
    phi = np.arccos((amp[:, 0] + amp[:, 2]) / (2 * amp[:, 1]))
    fields = (
        np.array([m["incident_counts"] for m in lights["modes"]]) / lights["divisions"]
    )
    np.testing.assert_allclose(fields @ fields.T, np.eye(26), atol=1e-9, rtol=0)
    rho = fields[:, [p["seam"] for p in contacts]]
    longitudinal = theta * (np.eye(3) - rho.T @ rho)
    crossing = theta * np.einsum("ji,jk,j->jik", rho, rho, 1 / np.sin(phi))
    return theta, phi, longitudinal, crossing


def spectrum(i):
    """Bound the first half of the isolated infinite-clock impulse response."""
    theta, phi, mat, cross = calibrate()
    lam = mat[i, i]
    g = cross[:, i, i]
    G = g.sum()
    z = np.exp(-G)
    # Two or more optical quanta, including any aliases.
    tail = 1 - z * (1 + G)
    s0 = RATES[0]

    def pole(s, w):
        return np.sin(w) / (2 * (np.cosh(s) - np.cos(w)))

    def bounds(s):
        first = z * pole(s, lam)
        once = z * g @ pole(s, lam + phi)
        radius = tail / np.expm1(s)
        return first + once + radius * np.array([-1, 1])

    # The first optical replicas are on the positive angular branch.
    assert min(phi) > 0.36 and max(lam + phi) < np.pi
    lead = z * np.sin(lam) * np.sinh(s0) / (2 * (np.cosh(0.12) - np.cos(lam)) ** 2)
    cost = tail / (4 * np.sinh(s0 / 2) ** 2)
    assert lead > cost
    a, b = bounds(s0) / 2
    # A grid certificate. At the left inequality even the smallest value
    # beats the largest possible half. The reverse test gives the other end.
    grid = np.arange(4000, 12000 + 1) / 100000
    lows, highs = np.array([bounds(s) for s in grid]).T
    lo, hi = grid[lows > b][-1], grid[highs < a][0]
    return dict(
        owners=[1, 10, 25][i],
        frequency=round(float(lam), 10),
        pole_only_half=round(float(np.arccosh(2 * np.cosh(s0) - np.cos(lam))), 9),
        no_radiation_weight=round(float(z), 9),
        multiple_weight=round(float(tail), 9),
        slope_lower=round(float(lead - cost), 6),
        half_interval=[float(lo), float(hi)],
    )


def contrasts(i):
    """Predicted overlap of the two freely propagated charge words."""
    _, phi, longitudinal, crossing = calibrate()
    angles = np.outer(TIMES, phi)
    light = np.sin(angles) @ crossing[:, i, :]
    phase = np.outer(TIMES, longitudinal[i]) + light
    loss = (1 - np.cos(angles)) @ crossing[:, i, i]
    cols = [j for j in range(3) if i != j]
    return np.exp(
        -loss[:, None]
        - 1j
        * (
            phase[:, i, None]
            + 2
            * np.column_stack(
                [
                    np.zeros(len(TIMES)),
                    phase[:, cols[0]],
                    phase[:, cols[1]],
                    phase[:, cols].sum(1),
                ]
            )
        )
    )


def preview():
    theta, phi, mat, _ = calibrate()
    return dict(
        source_sha256=digest(PAIR / "readings.json"),
        optical_sha256=digest(PAIR / "modes.json"),
        first_phase=round(float(theta), 10),
        minimum_optical=round(float(min(phi)), 9),
        longitudinal=mat.round(10).tolist(),
        contacts=[spectrum(i) for i in range(3)],
    )


if __name__ == "__main__":
    print(json.dumps(preview(), indent=2))

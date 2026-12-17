"""A swept aperture on the charged AC first-return records of World fork 204."""

import json
from pathlib import Path

import numpy as np

from ..row_27 import two_port as port

OUT = Path(__file__).with_suffix(".json")
SEED = 202612171344
N = 2**22


def banks():
    """Polar, equatorial and held sign settings. No label of a launch feeds a shutter."""
    u, gates = port.apparatus(0, 2)
    a = np.eye(6, dtype=complex)[2]
    y = gates[2] @ a
    c = gates[2] @ y
    # sky.prepare positive X, on the charged code. Check that H,J report 5 twice.
    x = y.copy()
    for word in ((3,), (2, 2, 3, 3, 3, 2, 2)):
        for k in word:
            x = gates[k] @ x
        x[4:] = 0
    success = np.vdot(x, x).real
    assert abs(success - 0.5) < 1e-13 and abs(x[2] - x[3]) < 1e-13
    v = np.column_stack((a, c, x / np.sqrt(success), y))
    obs = []
    for _ in range(port.STOP):
        v = u @ v
        obs.append(v[2:4].copy())
        v[2:4] = 0
    return np.array(obs), gates


def readings(obs):
    p = abs(obs) ** 2
    left, right = p.sum(axis=1)[:, :2].T
    # X and Y launches give the imaginary and real parts of the overlap.
    im, re = (p[:, 1, 2:] - p[:, 0, 2:]).sum(axis=0)
    visibility = np.hypot(re, im)
    return left, right, visibility


def design(obs):
    p, q, v = readings(obs)
    radius = 0.75
    purity = radius / v
    eta = np.sqrt((1 - v * v) / (1 - radius**2))
    m, d = (p + q) / 2, (p - q) / 2
    mask = np.zeros(port.STOP)
    mask[[5, 8]] = 1
    mask[12] = ((d - eta * m) @ mask) / (eta * m[12] - d[12])
    assert 0 < mask[12] < 1
    return purity, eta, mask


def report():
    obs, gates = banks()
    p, q, v = readings(obs)
    purity, eta, mask = design(obs)
    rng = np.random.default_rng(SEED)

    # Opposite input poles with common attenuation, fresh copies for each reader.
    def counts(law):
        m, d = (law[0] + law[1]) / 2, (law[0] - law[1]) / 2
        return [
            int(rng.binomial(N, round(float(m + s * purity * d), 12))) for s in (1, -1)
        ]

    # A different instrument. Prior to sharp AC readout, resolve the incoming side at 1.
    accept = np.array([1, (1 - eta) / (1 + eta)])
    alt = [port.observe(gates, obs[0, :, j], "Y") @ accept for j in (0, 1)]
    return {
        "registration": port.sky.registration()["manifest"],
        "seed": SEED,
        "attempts_per_pole": N,
        "visibility": round(float(v), 9),
        "purity": round(float(purity), 9),
        "target": round(float(eta), 9),
        "accept_13": round(float(mask[12]), 9),
        "sharp": counts([mask @ p, mask @ q]),
        "coherent": counts(alt),
        "first_only": counts([p[0], q[0]]),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))

"""Action and local clock calibration on the seven-holder one-colour guide."""

import json
from pathlib import Path

import numpy as np

from . import seven_flow as flow

OUT = Path(__file__).with_suffix(".json")
DATA, LAYERS, _ = flow.registration()
EDGES = tuple(e for t in range(5, 9) for e in LAYERS[t % 4])
D = np.stack(
    [np.eye(7)[flow.NAMES.index(i)] - np.eye(7)[flow.NAMES.index(j)] for i, j in EDGES],
    axis=1,
)
ANGLES = np.full(6, np.pi / 2)
# This comparison uses new trials at different counts, including the three waits at each leaf per sweep.
F = flow.propagator(LAYERS, 5, 9)


def pencil(d=D, angles=ANGLES):
    b = d.T @ d
    low = np.tril(b, -1)
    h = np.diag(1 / np.tan(angles / 2)) + 0.5j * (low - low.T)
    return b, h


def modes(d=D, angles=ANGLES):
    """Solve the stationary action first. No time series or measured phases in the input."""
    b, h = pencil(d, angles)
    r = np.linalg.inv(np.linalg.cholesky(b))
    x, w = np.linalg.eigh(2 * r @ h @ r.T)
    omega = 2 * np.arctan2(1, x[::-1])
    w = r.T @ w[:, ::-1]
    psi = d @ w
    w = w * (1 - np.exp(-1j * omega))
    quiet = np.ones(len(d)) / np.sqrt(len(d))
    return (
        np.r_[0, omega],
        np.column_stack([quiet, psi]),
        np.column_stack([np.zeros(len(angles)), w]),
    )


def replay(psi, angles=ANGLES, d=D):
    """Return every pre-turn odd rate, followed by the final columns."""
    p = []
    for field, a in zip(d.T, angles, strict=True):
        diff = field @ psi
        p.append(abs(diff) ** 2 / 2)
        psi = psi + (np.exp(-1j * a) - 1) * np.outer(field, diff) / 2
    return np.array(p), psi


def local_traces(y, angles=ANGLES, d=D):
    b, h = pencil(d, angles)
    c = b / 2 - 1j * h
    return np.linalg.solve(c, d.T @ y)


def beat(v, holder, sweeps):
    v = v * np.exp(-1j * np.angle(v[holder]))
    copies = np.column_stack(
        [(np.ones(7) / np.sqrt(7) + a * v) / np.sqrt(2) for a in (1, -1, 1j, -1j)]
    )
    hits = abs((np.linalg.matrix_power(F, sweeps) @ copies)[holder]) ** 2
    return hits, hits[0] - hits[1] + 1j * (hits[2] - hits[3])


def report():
    omega, v, w = modes()
    p, final = replay(v)
    np.testing.assert_allclose(final, F @ v, atol=1e-13)
    np.testing.assert_allclose(final, v * np.exp(-1j * omega), atol=1e-13)
    np.testing.assert_allclose(p, abs(w) ** 2, atol=1e-13)
    modes_read = []
    for k, freq in enumerate(omega):
        h = []
        if k:
            hits, z = zip(*(beat(v[:, k], 0, j) for j in (0, 1, 2)), strict=True)
            np.testing.assert_allclose(
                z, z[0] * np.exp(1j * freq * np.arange(3)), atol=1e-13
            )
            h = flow.pack(np.stack(hits))
        modes_read.append(
            dict(
                omega=round(float(freq), 12),
                marker=flow.pack(abs(v[:, k]) ** 2),
                pre_turn_odd=flow.pack(p[:, k]),
                A_beat_5_9_13=h,
            )
        )
    return dict(
        manifest_sha256=DATA["manifest_sha256"],
        holders=flow.NAMES,
        edges=list(EDGES),
        writes_per_sweep=4,
        frequency_unit="relative radians per sweep on the continuous release branch",
        probability_scale=flow.SCALE,
        modes=modes_read,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

"""Predict two transfers of finite charge packets without a periodic guide."""

import json
from math import acos, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

from . import guide_action, wave

OUT = Path(__file__).with_suffix(".json")
GRID = (np.arange(6) - 2.5) * pi / 3


def mode(k, g, chi, f=-1):
    """The branch with eigenvalue exp(-i omega) in the rotating frame."""
    d = (6 * f + 9) * chi / 2
    s = hypot(g, d)
    a, b = cos(s) + 1j * d * sin(s) / s, g * sin(s) / s
    x = np.array(
        [[a * np.exp(1j * d), 1j * b], [1j * b, (a * np.exp(1j * d)).conjugate()]]
    )
    y = np.array(
        [[a, -1j * b * np.exp(-1j * k)], [-1j * b * np.exp(1j * k), a.conjugate()]]
    )
    m = x @ y
    omega = acos(m[0, 0].real)
    v = (np.exp(1j * omega) * np.eye(2) - m)[:, 0]
    v /= np.linalg.norm(v)
    gauge = np.exp(1j * d * np.tile([0, 1, 1, 0], 3))
    source = gauge * np.kron(np.exp(1j * (pi + k) * np.arange(6)), v) / sqrt(6)
    return source, omega, b**2 * sin(k) / sin(omega)


def basis(g, chi):
    vectors, freq, speed = zip(*(mode(k, g, chi) for k in GRID), strict=True)
    return np.array(vectors).T, np.array(freq), np.array(speed)


def stop_rows(modes, freq, steps):
    return np.vstack([modes[[0, 11]] * np.exp(-1j * n * freq) for n in range(steps)])


def prepare(g, chi, direction):
    modes, freq, speed = basis(g, chi)
    h = stop_rows(modes, freq, 2)
    projection = np.eye(6) - h.conj().T @ np.linalg.solve(h @ h.conj().T, h)
    coeff = projection[:, 4 if direction == 1 else 1]
    coeff /= np.linalg.norm(coeff)
    return modes @ coeff, abs(coeff) ** 2, float(speed @ abs(coeff) ** 2)


def rates(guide, initial, copied=False):
    # Same preparation convention as wave. A acts within each cell.
    launch = guide.steps[0].conj().T @ initial
    rows = []
    for n in (1, 4, 7, 10):
        by_cell = (guide.matrix(n) * launch).reshape(12, 6, 2).sum(axis=2)
        rows.append(
            (abs(by_cell) ** 2).sum(axis=1) if copied else abs(by_cell.sum(axis=1)) ** 2
        )
    return np.array(rows)


def shifts(rows):
    return np.diff(np.asarray(rows).reshape(4, 6, 2).sum(axis=2) @ np.arange(6))


def report():
    reg = wave.registration()
    g, chi = guide_action.prices(reg)
    guide = wave.Guide(reg, -1)
    arms = []
    for direction in (-1, 1):
        state, weights, prediction = prepare(g, chi, direction)
        raw = rates(guide, state)
        marked = rates(guide, state, True)
        arms.append(
            {
                "direction": direction,
                "weights": weights.tolist(),
                "speed": prediction,
                "rates": raw.tolist(),
                "shifts": shifts(raw).tolist(),
                "copied": marked.tolist(),
                "copied_shifts": shifts(marked).tolist(),
            }
        )
    local = []
    for f in (-1, 0):
        guide = wave.Guide(reg, f)
        for k in guide_action.PITCHES:
            state, _, speed = mode(k, g, chi, f)
            launch = guide.steps[0].conj().T @ state
            p = [float(abs(guide.matrix(n)[6] @ launch) ** 2) for n in (1, 2, 4, 5)]
            local.append({"field": f, "pitch": k, "speed": speed, "rates": p})
    return {
        "manifest_sha256": reg["manifest_sha256"],
        "homes": reg["homes"],
        "grid": GRID.tolist(),
        "packets": arms,
        "local": local,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

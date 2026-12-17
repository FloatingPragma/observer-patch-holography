"""Two contact frequencies to the finite Klein–Gordon action on the World guide."""

import json
from math import acos, cos, hypot, sin, sqrt
from pathlib import Path

import numpy as np

from ..action import strict_price
from . import cross_pitch as cp
from . import free_phase, wave

OUT = Path(__file__).with_suffix(".json")
AGES = (0, 1, 2, 3, 7, 31)
PITCHES = (0.08, -0.08, 0.31, -0.31)
LAYERS = ((0, 4, 8), (1, 3, 5, 7, 9), (2, 6, 10))


def prices(reg):
    data = json.loads(strict_price.OUT.read_text())
    assert data["source"]["route"][:2] == reg["homes"][4:6]
    assert data["source"]["manifest"] == reg["manifest_sha256"]
    cal = data["calibration"]
    return strict_price.decode(cal["sharp"], cal["strict"])


def action(f, g, chi, *, active_only=False):
    """Independent scalar gates in path order. Return initial-step map and stiffness."""
    jump = np.array([(6 * (f if j % 2 == 0 else -3 - f) + 9) for j in range(11)])
    jump[0] = 6 * (3 + 4 * f) + 9
    d = chi * jump[2] / 2
    gauge = (-1.0) ** np.arange(6).repeat(2) * np.exp(1j * d * np.tile([0, 1, 1, 0], 3))

    def step(links):
        changes = jump * np.isin(np.arange(11), links) if active_only else jump
        e = chi * np.r_[0, changes.cumsum()]
        e -= e[2]
        matrix = np.diag(np.exp(-1j * e))
        for j in links:
            dh = (e[j + 1] - e[j]) / 2
            s = hypot(g, dh)
            z = 1j * sin(s) / s
            matrix[j : j + 2, j : j + 2] = np.exp(-1j * (g + e[j] + dh)) * np.array(
                [[cos(s) + dh * z, g * z], [g * z, cos(s) - dh * z]]
            )
        return matrix

    a, b, c = map(step, LAYERS)
    u = (a @ c @ b) * np.exp(1j * (2 * g + 3 * d)) * gauge * gauge.conj()[:, None]
    return u, 2 * np.eye(12) - u - u.conj().T


def interior(f, g, chi):
    d = chi * (6 * f + 9) / 2
    s = hypot(d, g)
    a = cos(s) + 1j * d * sin(s) / s
    p = (g * sin(s) / s) ** 2
    mass2 = 2 * (1 - p - (a * a * np.exp(1j * d)).real)
    k = (2 * p + mass2) * np.eye(12) - p * (np.eye(12, k=2) + np.eye(12, k=-2))
    return p, mass2, k


def profiles(k, parity):
    """Two orthonormal launch profiles in the carrier frame."""
    x = np.zeros((12, 2), complex)
    a = sqrt(1 + 2 * cos(k) + 2 * cos(2 * k))
    x[parity::2, 0] = np.exp(1j * k * (np.arange(6) - 3))
    x[parity::2, 1] = 1
    x[parity] = [-a, a]
    return x / sqrt(5 + a**2)


def response(k, u, stiffness):
    """Each observer probability as an affine function of three common launch moments."""
    rows = []
    for seat in cp.SEATS:
        x = profiles(k, seat % 2)
        y = u @ x
        arm = []
        for n in range(max(AGES) + 1):
            if n in AGES:
                a, b = x[seat]
                z = a * b.conjugate()
                arm.append(
                    [abs(b) ** 2, abs(a) ** 2 - abs(b) ** 2, 2 * z.real, -2 * z.imag]
                )
            x, y = y, 2 * y - stiffness @ y - x
        rows.append(arm)
    return np.asarray(rows)


def forecast(rows, early):
    """Use only the even detector at 1 and both detectors at 4."""
    cal = rows[[0, 0, 1], [0, 1, 1]]
    weights = rows[:, :, 1:] @ np.linalg.inv(cal[:, 1:])
    return rows[:, :, 0] + weights @ (early - cal[:, 0]), weights


def observed(guide, k):
    """Full Sector replay. Keep the same unknown preparation across both parities."""
    angles = np.array([0.4, 2.3, 4.7, 1.56])
    settings = np.array([0.21, 0.12, 0.15, 0.52])
    # Prepare as in free_phase, without using the recurrence or inferred prices.
    gauge = np.exp(1j * guide.d * np.tile([0, 1, 1, 0], 3))
    j = np.arange(6) - 3
    f = np.exp(1j * k * j)
    h = np.ones(6)
    h[0] = sqrt(1 + 2 * cos(k) + 2 * cos(2 * k))
    f[0] = -h[0]
    pair = f[:, None] + 0.71 * h[:, None] * np.exp(1j * angles)
    pair /= np.linalg.norm(pair, axis=0)
    measured = []
    for seat in cp.SEATS:
        source = np.zeros((12, 4), complex)
        source[seat % 2 :: 2] = pair * (gauge[seat % 2 :: 2] * (-1.0) ** j)[:, None]
        launch = guide.steps[0].conj().T @ source
        measured.append(
            [abs(guide.matrix(3 * n + 1)[seat] @ launch) ** 2 @ settings for n in AGES]
        )
    np.testing.assert_allclose(
        np.einsum("ijk,j->ik", free_phase.observe(guide, k, angles, 0.71), settings),
        np.array(measured)[:, :3],
        rtol=0,
        atol=1e-13,
    )
    return np.array(measured)


def models(f, g, chi):
    u, stiffness = action(f, g, chi)
    # A unitary alternative at the far end, invisible in the first two returns.
    flipped = u.copy()
    flipped[:, :2] *= -1
    return {
        "full": (u, stiffness),
        "end": (flipped, 2 * np.eye(12) - flipped - flipped.conj().T),
        "active": action(f, g, chi, active_only=True),
    }


def reading(guide, k, g, chi):
    rates = observed(guide, k)
    early = rates[[0, 0, 1], [0, 1, 1]]
    fits = {}
    for name, pair in models(guide.f, g, chi).items():
        pred, weights = forecast(response(k, *pair), early)
        fits[name] = {
            "rates": pred[:, 2:].tolist(),
            "max_gain": float(abs(weights).sum(axis=2).max()),
        }
    # Independent spatial and temporal stops of the original wave detector.
    rows = guide.terminal(k)
    signed = np.angle(wave.signed(rows) / wave.signed(guide.terminal(0)))
    p, m2, _ = interior(guide.f, g, chi)
    return {
        "field": guide.f,
        "launch": k,
        "gradient": float(signed),
        "frequency": wave.frequency(rows),
        "predicted_frequency": acos(1 - m2 / 2 - p * (1 - cos(signed))),
        "rates": rates.tolist(),
        "forecasts": fits,
    }


def report():
    reg = wave.registration()
    g, chi = prices(reg)
    results = []
    for f in (-1, 0):
        guide = wave.Guide(reg, f)
        assert tuple(map(tuple, guide.calendar)) == LAYERS
        results.extend(reading(guide, k, g, chi) for k in PITCHES)
    return {
        "manifest_sha256": reg["manifest_sha256"],
        "receivers": [reg["homes"][j] for j in cp.SEATS],
        "counts": [3 * n + 1 for n in AGES],
        "results": results,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

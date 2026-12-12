"""Three simultaneous contacts, with every red, blue and two-lower word retained."""

from itertools import permutations
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term

RED, BLUE, LOWER = 1, 2, 5
WORDS = sorted(set(permutations((RED, BLUE, LOWER, LOWER))))
X = np.array([0, 0, 1, 1])
Y = np.arange(4) / 2
HERE = Path(__file__).resolve().parent


def generator(angles):
    """Fourier variables for three commuting electric translations on the parked hand."""
    eye = np.eye(len(WORDS))
    H = np.zeros_like(eye, dtype=complex)
    for seam, theta in enumerate(angles):
        S = np.zeros_like(H)
        for j, word in enumerate(WORDS):
            change = swap_term(*word[seam : seam + 2])
            image = word[:seam] + (change.left, change.right) + word[seam + 2 :]
            S[WORDS.index(image), j] = np.exp(1j * change.flux * theta)
        H += (eye - S) / 2
    return H


def packet(red, blue):
    amplitudes = []
    for w in WORDS:
        if w[:2].count(LOWER) != 1:
            amplitudes.append(0)
            continue
        a = red if w.index(RED) in (0, 3) else 1
        b = blue if w.index(BLUE) in (0, 3) else 1
        amplitudes.append(a * b)
    return np.array(amplitudes, dtype=float)


def reading(blue, axis=Y, red=0, visibility=1.0):
    """Resolve symbols of the opening by their two lower positions.

    red=0 is an equal lottery of outer signs. The conditional visibilities
    refer to an unsigned pair, with the other colour facing the bridge.
    """
    if red not in (-1, 0, 1) or blue not in (-1, 1):
        raise ValueError("Use signed outer phases or the red lottery")
    values = np.asarray(axis)[[w.index(RED) for w in WORDS]]
    step = np.max(np.diff(axis))
    Z = np.diag(values)
    H = generator(np.zeros(3))
    speed = 1j * (H @ Z - Z @ H)
    acceleration = 1j * (H @ speed - speed @ H)
    rho = 0.0
    for sign in (-1, 1):
        v = packet(sign, blue)
        rho = rho + (1 + red * sign) * np.outer(v, v) / 16
    # On a line the charges fix every net write. Conditioning on an order
    # pair therefore groups exactly the terms with the same field overlap.
    # Keys (edge, inner) identify which bond changes and the other order.
    groups = np.zeros((2, 2))
    blank = rho.copy()
    constant = 0.0
    for i, w in enumerate(WORDS):
        for j, v in enumerate(WORDS):
            if not rho[i, j]:
                continue
            changed = [k for k in range(4) if (w[k] == LOWER) != (v[k] == LOWER)]
            a = rho[i, j] * acceleration[j, i].real
            if not changed:
                constant += a
            elif changed in ([0, 1], [2, 3]):
                edge = changed[0] // 2
                inner = w[2 if edge == 0 else 1] != LOWER
                groups[edge, int(inner)] += a
                blank[i, j] *= visibility
            else:
                assert a == 0 and H[i, j] == 0 and speed[i, j] == 0
                blank[i, j] = 0
    assert constant == 0
    bins = []
    for phase in (0, np.pi / 2, -np.pi / 2, np.pi):
        z = np.exp(1j * values * phase / step)
        bins.append(float(np.einsum("ij,ji,i,j", blank, H, z, z.conj()).real))
    return dict(
        bins=bins,
        mobility=float((bins[3] - bins[0]) * step**2 / 2),
        weights=groups[:, 1].tolist(),
        outer=groups[:, 0].tolist(),
        velocity=float((bins[1] - bins[2]) * step / 2),
    )


def calibrate(blue):
    """Read the physical Y kick and conditional response for the red lottery."""
    F = json.loads((HERE / "readings.json").read_text())["fine"]["gap"]
    result = reading(blue, visibility=F)
    assert result["velocity"] == 0 and result["outer"] == [0, 0]
    return {key: result[key] for key in ("bins", "mobility", "weights")}


if __name__ == "__main__":
    for blue in (-1, 1):
        print(blue, calibrate(blue))

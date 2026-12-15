"""Delayed endpoint work from one launch and a separate contact derivative."""

from hashlib import sha256
import json
from math import comb, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, momentum_work, strain_probe

OUT = Path(__file__).with_suffix(".json")
DEPTH = 16


def coefficients(depth):
    """H = Hermitian part of sum h[m] F^m. Common zero convention."""
    h = np.zeros(depth + 1, complex)
    h[:2] = [2 - pi / 2 - log(2), -2 * (1 - 1j)]
    for j in range(1, depth + 1):
        for m in range(j + 1):
            h[m] += 2 * (1 + 1j) * comb(j, m) * (-1j) ** m / (j * 2**j)
    return h


def modes(n, phases):
    delta = np.diff(np.eye(n), axis=0)
    a, b = (np.eye(n) - (1 + 1j) * d.T @ d / 2 for d in (delta[1::2], delta[::2]))
    values, vectors = np.linalg.eig(b @ a)
    for theta in phases:
        j = np.argmin(abs(values - np.exp(-1j * theta)))
        assert abs(values[j] - np.exp(-1j * theta)) < 1e-12
        v = vectors[:, j]
        yield v * v[0].conj() / abs(v[0])


def outcomes(n, inputs):
    """Keep the all-equal branch through both matchings on all 729 words."""
    pos = 3 ** np.arange(5, 5 - n, -1)
    z = np.zeros((729, len(inputs)), complex)
    z[0] = 1 / sqrt(2)
    z[pos] = np.array(inputs).T / sqrt(2)
    order = tuple(range(1, n - 1, 2)) + tuple(range(0, n - 1, 2))
    records = []
    for _ in range(DEPTH):
        z = wall.turn(z, order)
        assert np.max(abs(np.linalg.norm(z, axis=0) - 1)) < 1e-12
        # Match to (1 + axis 2)/sqrt(2). Sum over all spectator colours.
        rows = []
        for stride in pos:
            base = np.flatnonzero((np.arange(729) // stride) % 3 == 0)
            rows.append(
                [
                    np.sum(
                        abs(z[base] + axis.conjugate() * z[base + stride]) ** 2, axis=0
                    )
                    / 2
                    for axis in (1, 1j)
                ]
            )
        records.append(rows)
    return np.array(records).transpose(3, 0, 1, 2)


def amplitude(probs):
    return (2 * probs - 1) @ np.array([1, 1j])


def pulse(impulse, pair, h):
    hits = impulse[:, pair]
    x = amplitude(hits)
    response = (1 - 1j) * (x[:, 0] - x[:, 1]) / 2
    return dict(
        pair=list(pair),
        hits=hits.tolist(),
        work=float(2 * (h @ response).real),
        first_nonzero=int(np.flatnonzero(abs(response) > 1e-10)[0] + 1),
    )


def derivative(v, hits, h):
    a = amplitude(hits[:, :2])
    swapped = (v[0] - v[1]).conj() * (a[:, 1] - a[:, 0])
    estimate = np.real(h @ (0.5j * np.arange(1, len(h) + 1) * swapped))
    return dict(hits=hits[:, :2].tolist(), slope=float(estimate))


def read():
    raw = momentum_work.OUT.read_bytes()
    guide = json.loads(raw)
    ref = json.loads(strain_probe.OUT.read_bytes())
    h = coefficients(DEPTH)[1:]
    pulses, slopes = {}, []
    for n, rows in [(6, [0, 2]), (4, [1])]:
        pitches = np.array(guide["pitch"])[rows]
        omega = np.arccos((1 + np.cos(pitches)) / 2)
        phases = (np.pi / 2 + np.outer(omega, [-1, 1])).ravel()
        vectors = list(modes(n, phases))
        output = outcomes(n, [np.eye(n)[0], *vectors])
        pulses[f"near{n}"] = pulse(output[0], (2, 1), h)
        if n == 6:
            pulses["remote6"] = pulse(output[0], (3, 4), h)
        for i, v in enumerate(vectors):
            row = guide["modes"][rows[i // 2]][i % 2]
            slopes.append(
                dict(
                    n=n,
                    phase=float(phases[i]),
                    odd=row["S"] / n,
                    **derivative(v, output[i + 1], h),
                )
            )
    r = 1 / sqrt(2)
    return dict(
        chart=guide["chart"],
        momentum_sha256=sha256(raw).hexdigest(),
        sweeps=DEPTH,
        pulses=pulses,
        modal_prediction=ref["spectral_hypothesis"]["common_zero"],
        contact=slopes,
        work_gain=float(8 * sum(abs(h))),
        slope_gain=float(4 * np.arange(1, len(h) + 1) @ abs(h)),
        work_tail=4 * sqrt(2) * r ** (DEPTH + 1) / ((DEPTH + 1) * (1 - r)),
        slope_tail=2 * r**DEPTH,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))

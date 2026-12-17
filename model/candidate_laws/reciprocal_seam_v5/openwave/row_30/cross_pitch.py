"""Compare the common temporal phase of two gradients inside one v5 charge guide."""

import json
from math import cos
from pathlib import Path

import numpy as np

from . import wave

OUT = Path(__file__).with_suffix(".json")
STOPS = (1, 4, 7, 10)
SEATS = (6, 7)
PHASES = np.array([1, 1j, -1j])


def observe(guide, k):
    """Rows per detector. Columns 1,4,7,10 are fresh releases with no earlier read."""
    # Centre both pitches on cell 3. Apply the same inverse A at launch as in wave.
    j = np.arange(6) - 3
    f = np.exp(1j * k * j[:, None]) + PHASES
    gauge = np.exp(1j * guide.d * np.tile([0, 1, 1, 0], 3))
    transfer = [guide.matrix(n) @ guide.steps[0].conj().T for n in STOPS]
    rows = []
    for seat in SEATS:
        x = np.zeros((12, 3), complex)
        x[seat % 2 :: 2] = f * (gauge[seat % 2 :: 2] * (-1.0) ** j)[:, None]
        x /= np.linalg.norm(x, axis=0)
        rows.append(np.abs(np.column_stack([t[seat] @ x for t in transfer])) ** 2)
    return np.array(rows)


def decode(rates):
    """Complex diagonal cross products from charge probabilities only."""
    p = np.asarray(rates)
    if np.any(p[:, :, 0] <= 0):
        raise ValueError("Missing local launch normalization")
    centre = p[:, :, 1:] / p[:, :, :1]
    direct, plus, minus = centre.transpose(1, 0, 2)
    return 2 * direct - (plus + minus) / 2 + 0.5j * (plus - minus)


def positive_lift(rows):
    """Both diagonals of the positive-trace SU(2) representative at n=1,2,3."""
    _, t, u = wave.frames(rows)
    rot = np.linalg.solve(t, u)
    c = cos(wave.frequency(rows))
    z = (rot[0, 1] - rot[1, 0]) / (4 * c)
    a = complex(c, z)
    even = np.array([a, 2 * c * a - 1, (4 * c**2 - 1) * a - 2 * c])
    return np.array([even, even.conj()])


def forecast(first, rows, reference, slip=0.0):
    """Forecast raw answers at 4 and 7 and extrapolate to 10 from the same inputs."""
    signal = positive_lift(rows) * np.exp(1j * slip * np.arange(1, 4))
    amplitude = signal[:, None, :] + PHASES[None, :, None] * reference[:, None, :]
    return first[:, :, None] * abs(amplitude) ** 2 / abs(1 + PHASES[None, :, None]) ** 2


def runs():
    """A control at count 10 deliberately extrapolates past the usable interior."""
    reg = wave.registration()
    prior = json.loads(wave.OUT.read_text())
    assert prior["registration"] == reg
    for arm in prior["arms"]:
        guide = wave.Guide(reg, arm["field"])
        ref, *scans = arm["measurements"]
        assert ref["launch"] == 0
        reference = positive_lift(ref["rates"])
        for scan in scans:
            rates = observe(guide, scan["launch"])
            predicted = forecast(rates[:, :, 0], scan["rates"], reference)
            drift = forecast(rates[:, :, 0], scan["rates"], reference, scan["k"])
            yield arm, scan, rates, predicted, drift


def report():
    rows = []
    for arm, scan, rates, predicted, drift in runs():
        product = decode(rates)
        rows.append(
            {
                "field": arm["field"],
                "launch": scan["launch"],
                "rates": rates.tolist(),
                "centre_phase": np.angle(product.sum(axis=0)).tolist(),
                "max_rate_error": abs(rates[:, :, 1:] - predicted)
                .max(axis=(0, 1))
                .tolist(),
                "max_drift_error": abs(rates[:, :, 1:] - drift)
                .max(axis=(0, 1))
                .tolist(),
            }
        )
    return {
        "manifest_sha256": wave.stream.PIN,
        "receivers": [wave.PATH[j] for j in SEATS],
        "zero_pitch_multipliers": ["1", "i", "-i"],
        "stops": list(STOPS),
        "comparisons": rows,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

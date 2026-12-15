"""Fixed endpoint stencils and angular weights for the axial guide readout."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import surface_readout as sr

OUT = Path(__file__).with_suffix(".json")


def stencil():
    # (1-L)^2 (1 + 53 L/24 + 10103 L²/2880), L=sin²(theta/2).
    low = np.array([1.0, 2, 1]) / 4
    high = np.array([-1.0, 2, -1]) / 4
    poly = 10103 / 2880 * np.convolve(high, high)
    poly[1:4] += 53 / 24 * high
    poly[2] += 1
    return np.convolve(np.convolve(low, low), poly)


def sky():
    basis = np.polynomial.legendre.legvander(sr.POLES, 12)
    return np.linalg.lstsq(basis.T, np.eye(13)[0], rcond=None)[0]


def samples(w, records):
    appointments = sr.plan(records)
    apart = appointments[1:] - appointments[:1]
    taps = stencil()
    weights = np.correlate(taps, taps, mode="full")
    lag = apart[..., None] + np.arange(1 - len(taps), len(taps))
    if abs(lag).max() >= len(w) or abs(lag).min() < 2:
        raise ValueError("outside the return comparison")
    value = w[abs(lag)]
    return np.where(lag < 0, value.conj(), value) @ weights


def panel(w, records):
    arrivals = samples(w, records)
    gain = 2 * records[:, 8]
    price = np.pi * sr.N**2 * gain[0] * gain[1:]
    step = sr.SHIFTS[1:]
    expected = -gain[0] * gain[1:] / (0.75 * step**2)
    ideal = -0.5 * (0.5 + step) / (0.75 * step**2)
    scale = (0.5 / gain[0]) ** 2

    def method(weights):
        y = price * (arrivals @ weights)
        d = sr.compare(y)
        return dict(
            readings=y.real.round(10).tolist(),
            held_odd=round(float(d["held_odd_miss"]), 11),
            held_even=round(float(d["held_even_miss"]), 11),
            seventh_miss=round(float(d["seventh"] - d["seventh_prediction"]), 11),
            finite_error=round(float(max(abs(y - expected))), 10),
            anchored_error=round(float(max(abs(scale * y - ideal))), 10),
            anchored_seventh=round(float(y[6].real * scale), 10),
        )

    return dict(
        centre_scale=round(float(scale), 14),
        equally_weighted=method(np.ones(sr.BINS) / sr.BINS),
        corrected=method(sky()),
    )


def report(w):
    raw = json.loads(sr.OUT.read_bytes())
    return dict(
        group=raw["group"],
        manifest_sha256=raw["manifest_sha256"],
        source_sha256=sha256(sr.OUT.read_bytes()).hexdigest(),
        taps=stencil().round(15).tolist(),
        angular_weights=sky().round(15).tolist(),
        fields={
            k: panel(w, np.array(data["initial_comparisons"]))
            for k, data in raw["fields"].items()
        },
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(sr.guide.ordered(sr.guide.tapes(sr.guide.HORIZON))),
            indent=2,
            allow_nan=False,
        )
    )

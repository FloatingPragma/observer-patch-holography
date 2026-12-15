"""Finite signed frequency comparisons on the two equal-charge return tapes."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import guide_current as gc

OUT = Path(__file__).with_suffix(".json")
FREQUENCIES = np.array([0.5, -0.5, 1.0, -1.0, 1.5, -1.5])
SCALE = 50
WINDOWS = {
    "linear": 3,
    "log_first": 1,
    "log_second": 2,
    "fixed_first": 1,
    "fixed_second": 2,
}


def continuum(points=12):
    """Unscaled Fourier convention with h(t)=cos²(πt/4) for |t|<2."""
    x, weights = np.polynomial.legendre.leggauss(points)
    w = (np.arange(1024)[:, None] / 8 + (1 + x) / 16).reshape(1, -1)
    weights = np.tile(weights, 1024) / 16

    def power(v):
        k = 2 * v / np.pi
        return (2 * np.sinc(k) + np.sinc(k + 1) + np.sinc(k - 1)) ** 2

    direct = power(w - FREQUENCIES[:, None])
    thermal = w * np.exp(-2 * np.pi * w) / (-np.expm1(-2 * np.pi * w))
    correction = thermal * (direct + power(w + FREQUENCIES[:, None]))
    return {
        "linear": (direct * w) @ weights,
        "log": (direct * w + correction) @ weights,
    }


def window(name):
    """Return sample indices, times relative to centre, and net amplitudes."""
    centre = WINDOWS[name]
    i = np.arange(1, gc.HORIZON + 1)
    m = i / SCALE
    t = m - centre if name == "linear" else np.log(m / centre)
    inside = abs(t) < 2
    h = np.cos(t[inside] * np.pi / 4) ** 2
    if name.startswith("fixed"):
        h /= m[inside]
    return i[inside], t[inside], h


def response(w, t, h):
    """Positive lags and conjugate negative lags, including contact at zero."""
    if len(w) < len(t):
        raise ValueError("Missing lags")

    def read(s):
        f = h * np.exp(1j * s * t)
        c = np.correlate(f, f, mode="full")[len(f) - 1 :]
        return np.pi * (c[0] * w[0] + 2 * (c[1:] @ w[1 : len(c)])).real

    return np.array([read(s) for s in FREQUENCIES])


def report(w):
    observed = {}
    for name in WINDOWS:
        i, t, h = window(name)
        observed[name] = dict(
            samples=[int(i[0]), int(i[-1])],
            sum_weights=round(float(sum(h)), 9),
            readings=response(w, t, h).round(9).tolist(),
        )
    return dict(
        source_sha256=sha256(gc.OUT.read_bytes()).hexdigest(),
        scale=SCALE,
        frequencies=FREQUENCIES.tolist(),
        continuum={k: v.round(9).tolist() for k, v in continuum().items()},
        observed=observed,
    )


if __name__ == "__main__":
    tape = gc.tapes(gc.HORIZON)
    print(json.dumps(report(gc.ordered(tape)), indent=2, allow_nan=False))

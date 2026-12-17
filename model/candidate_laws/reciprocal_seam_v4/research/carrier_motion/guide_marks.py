"""Fixed-interval modular markers on the two v4 colour guides of N.82.

The launch group supplies the ordered scalar products. The other group
supplies a separate linear functional. No inferred optical rate enters
either. Each signed lag comes from fresh preparations.
"""

import json
from math import pi

import numpy as np

from . import cut_clock as c
from .registration import digest

STEP = 1 / 16
HOME = 1e-15
REMOTE = 1e-12
BASES = np.array([0.25, 0.5, 0.75])
R = np.exp(2 * pi * STEP)


def smooth(z):
    p = np.clip(z, 0, 1)
    return p**3 * (10 - 15 * p + 6 * p * p)


def receivers(data, n):
    ab, ea = c.read(data, "AB")
    ba, eb = c.read(data, "BA")
    assert c.SIGN_ERROR == REMOTE
    k = np.arange(-c.PAD, n)
    d = k[:, None] - np.arange(n)
    lag = np.where(d >= 0, ab[abs(d)].imag, -ba[abs(d)].imag)
    err = np.where(d >= 0, ea[abs(d)], eb[abs(d)])
    x = (k + 0.5) / n
    a = BASES[:, None] - x[None, :]
    sharp = (a > 0).astype(float)
    soft = smooth(0.5 + 4 * a) * smooth(2 + 10 * x)
    B = np.vstack((sharp, soft))
    return B @ lag, B @ err


def drift(clock, tolerance, op, do, times):
    # Whiten in the measured real metric. Bound both the metric and the
    # imaginary form perturbations by a Toeplitz row sum.
    n = len(clock.s)
    smallest = np.linalg.eigvalsh(clock.s)[0]
    sigma = 2 * tolerance[:n].sum() / smallest
    change = 2 * sigma / (1 - sigma)
    if sigma >= 1 or change >= clock.gap:
        raise ValueError("Endpoint")
    motion = change + np.sqrt((1 + sigma) / (1 - sigma)) * 2 * abs(times) * change / (
        clock.gap - change
    )
    dual = np.sqrt(np.diag(op @ np.linalg.solve(clock.s, op.T)))
    row = np.linalg.norm(do, axis=1) / np.sqrt(smallest)
    return (
        dual[:, None] * motion + row[:, None] * (1 + motion),
        {
            "gap": float(clock.gap),
            "minimum_real": float(smallest),
            "relative_input": float(sigma),
            "max_flow_error": float(max(motion)),
        },
    )


def score(t, e):
    # Enclose both ratios using errors on the four optical labels.
    a = np.diff(t)
    b = e[1:] + e[:-1]
    if np.any(a <= b):
        raise ValueError("Unordered marker")
    r, s = a[1:] / a[:-1]
    lo, low = (a[1:] - b[1:]) / (a[:-1] + b[:-1])
    hi, high = (a[1:] + b[1:]) / (a[:-1] - b[:-1])

    def nxt(x):
        return (1 + x) / (R + 1 + 1 / R - x)

    d = a[1]
    w = b[1]
    if hi >= R + 1 + 1 / R:
        raise ValueError("Step")
    return {
        "optical_labels": t.tolist(),
        "error": e.tolist(),
        "ratios": [float(r), float(s)],
        "enclosures": [[float(lo), float(hi)], [float(low), float(high)]],
        "constant_margin": float(lo - high),
        "half_line_margin": float(lo - 1 / R),
        "fourth_residual": float(a[2] - d * nxt(r)),
        "residual_interval": [
            float(a[2] - b[2] - (d + w) * nxt(hi)),
            float(a[2] + b[2] - (d - w) * nxt(lo)),
        ],
    }


def interval_reading(base, soft):
    # The smooth receiver has a known averaging width. Compare the same
    # aperture applied to a transported test in the continuum.
    if soft:
        u, h = np.polynomial.legendre.leggauss(48)
        x = base + u / 8
        h = h * (1 - u * u) ** 2
    else:
        x, h = np.array([base]), np.array([1.0])
    a = R ** np.arange(4)
    p = x[:, None] * a / (1 + x[:, None] * (a - 1))
    f = p * (1 - p)
    return (h @ (f * p)) / (h @ f) - 1


def compare(data, n):
    home, budget = c.read(data, "AA")
    # c.read uses a uniform sign allowance. Its linear terms scale
    # directly, and this scaling overestimates the quadratic term.
    budget *= HOME / c.SIGN_ERROR
    clock = c.Clock(home, n)
    op, do = receivers(data, n)
    times = STEP * np.arange(4)
    err, info = drift(clock, budget, op, do, times)
    x = (np.arange(n) + 0.5) / n
    f = x * (1 - x)

    def read(q, turn=1):
        values = op @ clock.move(q[:, None], turn * times)
        return values, err * np.sqrt(q @ clock.s @ q)

    u, du = read(f)
    v, dv = read(x * f)
    if np.any(abs(u) <= du):
        raise ValueError("Gain")
    t = n * (v / u - 1)
    e = n * (dv + abs(v / u) * du) / (abs(u) - du)
    reverse = n * (read(x * f, -1)[0] / read(f, -1)[0] - 1)
    rows = []
    for i in range(6):
        b = float(BASES[i % 3])
        target = n * interval_reading(b, i >= 3)
        item = score(t[i], e[i])
        rows.append(
            {
                "centre": b,
                **item,
                "reverse_first_step": float(reverse[i, 1] - reverse[i, 0]),
                "max_vs_matched_aperture": float(max(abs(t[i] - target)) / n),
            }
        )
    return {
        **info,
        "least_gain": float(abs(u).min()),
        "sharp": rows[:3],
        "smooth": rows[3:],
    }


def make():
    raw = json.loads(c.INPUT.read_bytes())
    assert digest(c.MANIFEST) == raw["manifest_sha256"]
    assert raw["writes_per_sweep"] == 2 and raw["first_taps"] == {"A": 1542, "B": 1546}
    return {
        **{
            k: raw[k]
            for k in (
                "run",
                "release",
                "seed",
                "manifest_sha256",
                "first_taps",
                "writes_per_sweep",
            )
        },
        "source_sha256": digest(c.INPUT),
        "scope": "Simulated two-path signs, one fixed real span per window. The marker is a ratio of ordered responses, not a physical time of flight.",
        "phase_step": STEP,
        "past_half_line_ratio": float(1 / R),
        "home_sign_allowance": HOME,
        "remote_sign_allowance": REMOTE,
        "windows": {str(n): compare(raw["probabilities"], n) for n in (320, 640)},
    }


if __name__ == "__main__":
    print(json.dumps(c.clean(make()), indent=1, allow_nan=False))

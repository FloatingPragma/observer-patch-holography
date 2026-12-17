"""A fixed calibration test on unmarked, released v5 World comparisons."""

import json
from functools import cache
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...research.holography.common.settled.stationprobe import probe

OUTPUT = Path(__file__).with_suffix(".json")
SEED, N = 202612171510, 2**30
NAMES = ("load+", "load-", "transfer+", "transfer-")
STOP = 4
PORTS = ("HY", "UT")
AXES = "XYZ"
SIGNS = (1, -1)
STOPS = 9


def mixture():
    """Centre and plus. Each has two active inputs and one blank."""
    return (
        np.array(
            [
                [x for k in (1, t) for x in (8 + s * k, 8 + s * k, 16 - 2 * s * k)]
                for t in SIGNS
                for s in SIGNS
            ]
        )
        / 64
    )


@cache
def starts():
    occ = probe.hardware()[0]
    columns = np.hstack([probe.radii.register(k)[0] for k in ("centre", "plus")])
    # The helper path H,Y,557,549 has the same neutral action as A,C,728,776.
    polar = np.column_stack(
        [probe.path.sky.prepare(a, sign)[2:4] for a in AXES for sign in SIGNS]
    )
    combined = (occ[:, 8:] @ polar)[:, :, None] * (occ[:, :8] @ columns)[:, None, :]
    return combined.reshape(len(occ), 36)


def readout(v):
    """Probe sign, source letter, detector, axis, outcome (+,-,both,neither)."""
    gates = probe.hardware()[1]
    banks = []
    # Swap UT with HY by four whole exchanges after the chosen stop.
    for port in PORTS:
        if port == "UT":
            for j in (7, 6, 8, 7):
                v = gates[j] @ (gates[j] @ v)
        banks.append(np.stack([probe.read(v, a) for a in AXES], axis=1))
    return np.stack(banks, axis=1).reshape(6, 6, 2, 3, 4)


@cache
def experiment(joined=True):
    """Stop each fresh copy once. Keep the source letters hidden."""
    step = probe.hardware()[2][joined][0]
    v = starts()
    rows = []
    for _ in range(STOPS):
        v = step @ v
        rows.append(np.einsum("ml,slpao->mspao", mixture(), readout(v)))
    p = np.array(rows)
    assert p.shape == (STOPS, 4, 6, 2, 3, 4)
    assert np.allclose(p.sum(axis=-1), 1)
    return p


def response(p):
    """Half the difference of opposite sign means. Rows read, columns launched."""
    signal = p[..., 0] - p[..., 1]
    return np.moveaxis((signal[..., ::2, :, :] - signal[..., 1::2, :, :]) / 2, -3, -1)


def draws(rng, p, trials=N):
    """Group independent detector results in (+,-,both,empty) order."""
    flat = np.maximum(p.reshape(-1, 4), 0.0)
    flat = flat / flat.sum(axis=1, keepdims=True)
    return np.array([rng.multinomial(trials, row) for row in flat]).reshape(p.shape)


def determinant_range(a, eps):
    """Multiaffine on a box, so the extrema occur at corners."""
    bits = np.arange(512)[:, None] >> np.arange(9)
    offsets = (2 * (bits & 1) - 1).reshape(-1, 3, 3)
    d = np.linalg.det(a + eps * offsets)
    return np.array([d.min(), d.max()])


def ray_margin(a, b, eps):
    """Necessary real eigenvalue for a pair of scaled rotations."""
    left, right = (determinant_range(m, eps) for m in (a, b))
    assert left.prod() > 0 and right.prod() > 0
    ratios = np.cbrt(left[:, None] / right)
    lo, hi = ratios.min(), ratios.max()
    grid = np.linspace(lo, hi, 65)
    margin = np.linalg.svd(a - grid[:, None, None] * b, compute_uv=False)[:, -1]
    grid_error = (hi - lo) / 128 * np.linalg.norm(b, 2)
    allowance = 3 * eps * (1 + max(abs(lo), abs(hi)))
    return np.array([lo, hi, margin.min() - grid_error, allowance])


def report():
    reg = probe.prepare()
    rng = np.random.default_rng(SEED)
    p = experiment()[STOP - 1]
    counts = draws(rng, p)
    # Reserve the mixtures. Their probabilities use fresh draws.
    held = draws(rng, (p[:, :2] + p[:, 2:4] + p[:, 4:6]) / 3)
    forecast = (counts[:, :2] + counts[:, 2:4] + counts[:, 4:6]) / (3 * N)
    error = float(abs(forecast - held / N).max())
    # 72 signed matrix entries and 192 held-bin predictions.
    eps = sqrt(log(2 * (72 + 192) / 1e-6) / N)
    assert error < eps
    m = response(counts / N)
    checks = [
        ray_margin(m[j, port], m[j + 1, port], eps) for j in (0, 2) for port in range(2)
    ]
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": probe.HOMES,
        "arms": NAMES,
        "ports": PORTS,
        "axes": AXES,
        "outcomes": ["+", "-", "both", "empty"],
        "launch": ["+X", "-X", "+Y", "-Y", "+Z", "-Z"],
        "seed": SEED,
        "stop": STOP,
        "trials": N,
        "counts": counts.tolist(),
        "held": held.tolist(),
        "max_frequency_error": error,
        "simultaneous_tolerance": eps,
        "calibration": {
            "columns": [
                "lower_ratio",
                "upper_ratio",
                "min_singular_lower",
                "allowance",
            ],
            "rows": ["load HY", "load UT", "transfer HY", "transfer UT"],
            "values": np.array(checks).tolist(),
        },
    }


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(report(), separators=(",", ":")) + "\n")

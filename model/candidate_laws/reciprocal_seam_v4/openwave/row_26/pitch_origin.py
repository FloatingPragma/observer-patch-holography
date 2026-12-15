"""Counterphased impulses on a line and two conditional pitch-centre tests."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ..row_23 import cell_kick as kick
from . import turn_pitch as wave

OUT = Path(__file__).with_suffix(".json")


def shifts(mode, base, driven):
    """Fresh sharp tests and two adjacent-cell fringes on each eigenray."""
    ports = []
    for j, sign in enumerate((1, -1)):
        k = sign * mode["k"]
        ray = kick.modes(base, k)[:, j]
        x = kick.launch(k, ray)
        ports.append([kick.fringe(kick.release(*driven, x, n)) for n in (1, 2)])
    phases = np.arcsin(5 * np.array(ports)[:, :, 1] - 1)
    return dict(
        ports=np.array(ports).tolist(),
        half_split=((phases[0] - phases[1]) / 2).tolist(),
        common=phases.mean(axis=0).tolist(),
    )


def origin(k1, k2, b1, b2):
    if b1 == b2:
        raise ValueError("unresolved angular difference")
    return (k2 * b2 - k1 * b1) / (b1 - b2)


def gains(modes, offset):
    return [m["omega"] / (m["v"] * (m["k"] + offset)) for m in modes]


def alternatives(modes):
    """Counterfactual bearings only. A fitted positive F is necessary."""
    a, b = gains(modes, pi)
    arms = []
    for r in (0.25, 0.375, 0.5):
        q = sqrt(1 - r * r)
        u, v = [q + r * r * alpha / q for alpha in gains(modes, 0)]
        scale = (u - v) / (a - b)
        arms.append(dict(radius=r, ratio=u / v, carrier_intercept=v - scale * b))
    return dict(carrier_ratio=a / b, blank_examples=arms)


def report():
    raw = wave.OUT.read_bytes()
    source = json.loads(raw)
    links = kick.waves.wiring(False)
    assert source["manifest_sha256"] == kick.waves.step.PIN
    runs = []
    for f in (-1, 0):
        modes = [m for m in source["runs"] if m["f"] == f]
        base = kick.guide(links, f, [0] * 9)[:2]
        driven = kick.guide(links, f, [i % 2 for i in range(9)])[:2]
        sharp = kick.calibrate(*driven)
        runs.append(
            dict(
                f=f,
                sharp=np.array(sharp).tolist(),
                gradient=float(sum(kick.increments(sharp, pi / 4))),
                trials=[shifts(m, base, driven) for m in modes],
                controls=alternatives(modes),
            )
        )
    return dict(
        turn_pitch_sha256=sha256(raw).hexdigest(),
        runs=runs,
        measured_bearings=None,
        physical_offset=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

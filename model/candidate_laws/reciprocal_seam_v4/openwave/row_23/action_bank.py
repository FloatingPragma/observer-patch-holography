"""One pulse on the ramp minimum. Compare price loss at one and two switches."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import action_ramp as ramp

OUT = Path(__file__).with_suffix(".json")


def projectors(h):
    """Group the active eigenprices, keeping all equal-price coherences."""
    values, u = np.linalg.eigh(h)
    blocks = np.split(u, np.flatnonzero(np.diff(values) > 1e-8) + 1, axis=1)
    return np.stack([v @ v.conj().T for v in blocks])


def meter(h, x, start, angle):
    """Initial price columns after the circulation. The payment follows visit A."""
    left, right = (expm(-1j * p) for p in h)
    fired = np.exp(-1j * angle * x) * start
    parts = (projectors(h[0]) @ (left @ fired)).T
    initial = np.vdot(start, h[0] @ start).real
    result = {}
    for label, obs, channels in (
        ("after_AB_switch", h[1], parts),
        ("back_to_A", h[0], right @ parts),
    ):
        table = channels.conj().T @ obs @ channels
        # Inner products of bank states raised on different initial prices.
        total = {}
        for setting, cross in (("sharp", 0), ("coherent", 1 / 4), ("free", 1)):
            gram = cross + (1 - cross) * np.eye(len(table))
            total[setting] = float((gram * table).sum().real - initial)
        total["inferred"] = 4 * total["coherent"] - 3 * total["sharp"]
        result[label] = total
    return result


def report():
    source, _, _, x, _ = ramp.a.edge.apparatus()
    h = ramp.a.scores(source)
    lift, u = ramp.sample(h, 1)
    ground = int(np.argmin(lift))
    start = u[:, ground]
    blank = meter(h, x[0], start, 0)
    pulse = meter(h, x[0], start, 0.5)
    contrast = {
        stop: {key: val - blank[stop][key] for key, val in row.items()}
        for stop, row in pulse.items()
    }
    return dict(
        scope="Calculated mean losses for supplied active-price switches, angular units.",
        manifest_sha256=ramp.a.edge.p.c.waves.step.PIN,
        holders=ramp.a.edge.p.PATH,
        ground=ground,
        prices=[len(projectors(v)) for v in h],
        blank=blank,
        pulse=pulse,
        contrast=contrast,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

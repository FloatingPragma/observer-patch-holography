"""One-sweep packet return from phase-tagged launches and ordinary address reports."""

from hashlib import sha256
import json
from math import asin, sqrt
import os
from pathlib import Path

import numpy as np

from . import passage as p

EPS = 1e-6
SCALE = 27


def decode(sizes, scores):
    """Unnormalized contrasts. A marked preparation has its own sizes."""
    if not np.isclose(sum(sizes), 8, atol=1e-10, rtol=0):
        raise ValueError("Check source normalization")
    return SCALE * sum(
        z.conjugate() * s * complex(*pair) / 4
        for z, s, pair in zip(p.PHASES, sizes, scores, strict=True)
    )


def pair(z):
    return [float(z.real), float(z.imag)]


def floor(close, visibility, sweeps):
    """Lower probability for separation <= 4 at every stop through sweeps."""
    if not 0 <= close <= 1 or not 0 <= visibility <= 1 or sweeps < 0:
        raise ValueError("Invalid probability, visibility or duration")
    return max(0.0, 1 - (sqrt(1 - close) + sweeps * sqrt(2 * (1 - visibility))) ** 2)


def measure(v, ldc=None):
    u = p.unit(np.ones_like(v))
    weight = (v / u).conj() / SCALE
    assert abs(weight).max() <= 1
    scores = [[], []]
    sizes = []
    for z in p.PHASES:
        raw = u + z * v
        sizes.append(float(np.linalg.norm(raw) ** 2))
        start = p.unit(raw)
        end = p.flight(start, 2, 1, ldc)
        for row, w in zip(scores, [start, end], strict=True):
            row.append(pair(weight @ (abs(w) ** 2)))
    zero, a = [decode(sizes, row) for row in scores]
    assert abs(zero - 1) < 1e-12 and abs(a) <= 1
    x, y = p.coordinates(2)
    close = float((abs(v) ** 2)[y - x <= 4].sum())
    err = 2 * sqrt(2) * SCALE * EPS
    return dict(
        sizes=sizes,
        scores=scores,
        zero=pair(zero),
        return_amplitude=pair(a),
        phase=float(np.angle(a)),
        visibility=float(abs(a)),
        chord_rms=sqrt(2 * (1 - abs(a))),
        phase_error=asin(err / abs(a)),
        initial_close=close,
        close_floor_78=p.reported_lower(floor(close, abs(a), 78)),
        close_floor_20_with_error=p.reported_lower(floor(close - EPS, abs(a) - err, 20)),
    )


def packet_prediction(order):
    """Envelope approximation on the high branch, with cell momentum Jacobian."""
    t = 0.5 + p.WIDTH * p.RAYS
    weight = np.exp(-(p.RAYS**2) / 2) / p.q(order, t)
    phase = np.array([p.study.phases(order, y)[2] for y in t])
    return weight @ phase / weight.sum()


def read(mounted=False, ldc=None):
    wire = p.step.wire(mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    guide = Path(p.step.__file__).with_suffix(".json").read_bytes()
    assert record["source"] == sha256(guide).hexdigest()
    chart = json.loads(guide)
    assert all(
        chart[key] == wire[key]
        for key in ("holders", "layers", "priorities", "manifest_sha256")
    )
    compact = measure(p.spin(2, 0.5, p.TARGET)[1].sum(1), ldc)
    split = measure(p.separated(), ldc)
    for is_split, trial in [(False, compact), (True, split)]:
        [control] = [
            r
            for r in record["trials"]
            if r["d"] == 0.58 and r["target_size"] == 2 and r["split"] == is_split
        ]
        assert abs(trial["initial_close"] - control["close"][0]) < 1e-12
    return dict(
        source=sha256(raw).hexdigest(),
        manifest_sha256=wire["manifest_sha256"],
        counts=len(wire["layers"]),
        scale=SCALE,
        score_error=EPS,
        compact=compact,
        split=split,
        compact_grid=pair(packet_prediction(2)),
        independent_singles_grid=pair(packet_prediction(1) ** 2),
    )


if __name__ == "__main__":
    p.cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__)

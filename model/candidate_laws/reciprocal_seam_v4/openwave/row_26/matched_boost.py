"""A source combination independent of the scalar curvature improvement."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from . import harmonic_stress as h

OUT = Path(__file__).with_suffix(".json")
SPEEDS = (9 / 16, 1.0)
IMPROVEMENTS = (-1 / 6, 0.0, 1 / 12)
G = h.ETA


def moving(axis, s):
    if s < 0 or axis not in (1, 2):
        raise ValueError("invalid comparison frame")
    v = np.zeros(4)
    v[0] = sqrt(1 + s)
    v[axis] = sqrt(s)
    return v


def matched(s, b):
    if s <= 0 or abs(b) >= 6:
        raise ValueError("need two moving frames")
    return np.array([moving(1, s * (1 - b / 6)), moving(2, s * (1 + b / 6))])


def read(tensor, frames):
    return np.einsum("ni,ij,nj->n", frames, tensor, frames)


def volume_per_coupling(tensor):
    """Small-diamond H under the conditional Einstein response."""
    return tensor / 30 - G * np.trace(G @ tensor) / 45


def three_frames(rest, x, y, b):
    mean = (x + y) / 2 - rest
    return y - x + (b / 3) * mean


def observation(s, a, conf, extra):
    b = a * a
    pair = matched(s, b)
    axes = np.array([moving(1, 0), moving(1, s), moving(2, s)])
    comparisons = []
    for c in IMPROVEMENTS:
        tensor = conf + c * extra
        hu = volume_per_coupling(tensor)
        tx, ty = read(tensor, pair)
        hx, hy = read(hu, pair)
        rest, x, y = read(hu, axes)
        comparisons.append(
            dict(
                improvement=c,
                source_x=tx,
                source_y=ty,
                difference=ty - tx,
                diamond_per_coupling=hy - hx,
                area_per_coupling=-(4 * pi / 15) * (ty - tx),
                equal_speed_diamond=y - x,
                rest_subtracted_mean=(x + y) / 2 - rest,
                corrected=three_frames(rest, x, y, b),
            )
        )
    return dict(
        squared_spatial_component=s,
        velocities=[v[i] / v[0] for i, v in enumerate(pair, 1)],
        frames=pair.tolist(),
        cases=comparisons,
        expected_source=2 * s * a**5 / 3,
        expected_diamond_per_coupling=s * a**5 / 45,
        expected_entropy=16 * s * pi**2 * a**5 / 45,
        three_frame_error_multiplier=2 + b / 3,
    )


def report():
    rec = json.loads(h.OUT.read_bytes())
    if rec["manifest_sha256"] != h.sha256(h.t.pair.MANIFEST.read_bytes()).hexdigest():
        raise ValueError("slice calibration")
    k = np.array(rec["gain_coefficients"])
    a = k @ np.array(rec["point"])
    signs = 2 * h.t.guide.ordered(np.array(rec["sweeps_0_to_4_XY"])).imag
    trials = {}
    for n in (160, 320):
        _, _, _, conf, extra = h.sources(k, h.pulse(k, n, signs))
        trials[str(n)] = [observation(s, a, conf, extra) for s in SPEEDS]
    return dict(
        group=rec["group"],
        manifest_sha256=rec["manifest_sha256"],
        calibration=h.OUT.name,
        scope="Scalar source differences from prepared sign tapes. Geometry conditional on a common calibrated metric and linear response.",
        A=a,
        b=a * a,
        trials=trials,
        second_over_first=SPEEDS[1] / SPEEDS[0],
        measured_area=None,
        measured_diamond=None,
        gravitational_strength=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

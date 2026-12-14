"""Can one charged v4 branch supply the slower probe? Local current records."""

from itertools import product
import json
from math import asin, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from ..row_30 import waves

OUT = Path(__file__).with_suffix(".json")
ERROR = 1e-8


def trial(s, ix, k):
    """Specify the spinor by central two-count calibration, on fresh copies."""

    def transmit(ray, n):
        x = np.zeros(10, complex)
        x[ix] = np.kron(np.exp(1j * (pi + k) * np.arange(-2, 3)), ray) / sqrt(5)
        return s.evolve(n, x)[ix]

    central = np.column_stack([transmit(b, 2)[4:6] for b in np.eye(2)]) * sqrt(5)
    central /= np.sqrt(np.linalg.det(central))
    if np.trace(central).real < 0:
        central *= -1
    eig, vec = np.linalg.eig(central)
    ray = vec[:, np.argmin(eig.imag)]
    stops = [abs(transmit(ray, n)[3:7]) ** 2 for n in (1, 2)]
    current = 5 * (stops[1] - stops[0]) * np.array([-1, 1, -1, 1])
    # Separate spatial comparison with a fixed first-site launch.
    a, b = transmit([1, 0], 2)[4:8].reshape(2, 2)
    fringe = [float(np.vdot(r, r).real / 2) for r in (a - b, a + 1j * b)]
    return dict(
        pitch=k, fringe=fringe, hits=np.array(stops).tolist(), current=current.tolist()
    )


def residual(pairs, eps):
    """Interval on the departure from an affine 1/v² vs 1/k², including ± pitches."""
    xs, ys = [], []
    for pair in pairs:
        pitches = []
        speeds = []
        for row, sign in zip(pair, (1, -1), strict=True):
            x, y = row["fringe"]
            if 5 * (x - eps) - 1 <= 0:
                raise ValueError("positive cosine required")
            pitches.extend(asin(sign * (5 * (y + e) - 1)) for e in [-eps, eps])
            # 1239 gain, normalization fixed by the equal five-cell launch.
            a, b = row["hits"]
            v = 5 * sign * (b[1] - a[1])
            speeds.extend((v - 10 * eps, v + 10 * eps))
        if min(pitches) <= 0 or min(speeds) <= 0:
            raise ValueError("unresolved direction")
        xs.append([max(pitches) ** -2, min(pitches) ** -2])
        ys.append([max(speeds) ** -2, min(speeds) ** -2])
    if not xs[0][0] > xs[1][1] or not xs[1][0] > xs[2][1]:
        raise ValueError("unresolved pitch order")
    r = [(b - c) / (a - b) for a, b, c in product(*xs)]
    values = [c - b + t * (a - b) for a, b, c, t in product(*ys, [min(r), max(r)])]
    return [min(values), max(values)]


def read():
    records = json.loads(Path(waves.__file__).with_suffix(".json").read_bytes())
    links = waves.wiring(False)
    assert records["manifest_sha256"] == waves.step.PIN
    out = []
    for source in records["charged"]:
        f = source["f"]
        s, ix, external = waves.short.alternating(links, f, waves.PATH)
        assert external == records["charged"][f + 1]["external"]
        p = source["transfer"]
        r = source["records"][0]
        c0 = sqrt((5 * sum(r["returns"][0]) - 1) / 2)

        def current(k):
            return p * sin(k) / sqrt(1 - (c0 - p * (1 - cos(k))) ** 2)

        k0 = brentq(lambda k: current(k) - 0.5, 0, 0.5)
        pairs = [
            [trial(s, ix, sign * factor * k0) for sign in (1, -1)]
            for factor in (0.5, 1, 2)
        ]
        out.append(dict(f=f, k0=k0, pairs=pairs, departure=residual(pairs, ERROR)))
    return dict(
        manifest_sha256=waves.step.PIN,
        holders=list(waves.PATH),
        error_per_probability=ERROR,
        arms=out,
        geodesic_double_pitch_speed=2 / sqrt(10),
        measured_curved_flight=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))

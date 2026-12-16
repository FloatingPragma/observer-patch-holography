"""An unlabelled sign comparison carrying shear but no one-bank signal."""

from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import toeplitz

from . import screen_return as s
from . import count_flag

OUT = Path(__file__).with_suffix(".json")
N = 80
H = 8
SIDE = 1 / 16  # half side
STEP = 1 / 16
A, B = 3 / 5, 4 / 5
SIGNS = (-1, 1)


def envelope():
    z = np.arange(-H, H + 1) / N
    return np.array([z**3 / (3 * A * B), -(z**2) / A])


def response():
    """Transfer calibration on sharp launches. First row quadratic, second linear."""
    t = envelope()
    w = s.ordered(s.apparatus(2 * H))
    gram = toeplitz(w)
    norms = np.sqrt(np.diag(t @ gram @ t.T).real)
    return (t @ gram.T).imag / norms[:, None], 1 / (N * norms)


def probe(table, axis, point):
    """Conditional signed means over four equally likely directions."""
    mean = np.zeros(2)
    for a, b in product(SIGNS, repeat=2):
        k = -N * (a * A * point[axis] + b * B * point[2])
        if abs(k - round(k)) > 1e-11 or abs(k) >= H:
            raise ValueError("query needs a centred difference inside the grid")
        mean += np.array([a * b, a]) * table[:, H + round(k)] / 4
    return mean


def coincidence(table, point, other, arm, erase=False):
    """Mean product for one arm. Each guide returns +1, -1, or a miss scored zero."""
    values = 0.0
    flips = SIGNS if erase else (1,)
    for source, first, sign, flip in product((0, 1), (0, 1), SIGNS, flips):
        # Source 0 uses xz, arm*y; source 1 uses -arm*x, yz.
        sx = sign if source == 0 else -arm * sign
        sy = arm * sign if source == 0 else sign
        a = probe(table, 0, (point, other)[first])[source]
        b = probe(table, 1, (other, point)[first])[1 - source]
        values += sx * a * sy * b * flip / (8 * len(flips))
    return float(values)


def read(table, scales, centre, i, j):
    e = np.eye(3) * STEP
    pair = np.zeros(2)
    for u, v in product(SIGNS, repeat=2):
        p = centre + u * e[i]
        q = centre + v * e[j]
        for k, arm in enumerate((1, -1)):
            pair[k] += u * v * coincidence(table, p, q, arm) / 4
    return pair, float((pair[0] - pair[1]) / (4 * np.prod(scales) * STEP**2))


def calibration(table):
    k = 3
    return table[:, H + k] / np.array(
        [(k**2 + 1 / 3) / (N**2 * A * B), -2 * k / (N * A)]
    )


def panel():
    t, _ = response()
    scales = calibration(t)
    sides = []
    for i, side in ((1, 1), (0, 1), (1, -1), (0, -1)):
        p = side * SIDE * np.eye(3)[1 - i]
        raw, value = read(t, scales, p, i, 2)
        oriented = side * (1 if i == 1 else -1)
        sides.append(
            dict(
                centre=p.tolist(),
                component="xyz"[i] + "z",
                orientation=oriented,
                plus=float(raw[0]),
                minus=float(raw[1]),
                value=value,
            )
        )
    circulation = sum(row["orientation"] * row["value"] for row in sides) * 2 * SIDE
    return dict(
        scales=scales.tolist(),
        calibration=t[:, H + 3].tolist(),
        sides=sides,
        circulation=circulation,
    )


def profiles(point):
    x, y, z = point
    return np.array([[x * z + y, y * z - x], [x * z - y, y * z + x]]) / sqrt(2)


def contrast(p, q):
    terms = (profiles(p) * profiles(q)).mean(axis=1)
    return terms[0] - terms[1]


def moving_readout(centre, velocity):
    """Pull back to one clock. Proper velocity here is the spatial part of u."""
    h = STEP
    return float(-2 * contrast(centre + h * velocity, centre) / h**2)


def oblique(table, scales):
    """Two extra joint questions, using no angular or gain readjustment."""
    point = SIDE * np.array([1 / 3, 2 / 3, 1])
    entries = []
    for sign in (1, -1):
        old = SIDE * np.array([1, sign, 0])
        raw = [coincidence(table, old, point, s) for s in (1, -1)]
        entries.append(
            dict(raw=raw, measured=float((raw[0] - raw[1]) / (4 * np.prod(scales))))
        )
    return entries


def report():
    r = panel()
    table, _ = response()
    r["oblique"] = oblique(table, calibration(table))
    p = SIDE * np.eye(3)[0]
    u = np.array([0, 1, 1])
    r["boosts"] = [moving_readout(p, x) for x in (u, u * np.array([1, -1, 1]))]
    r["regional_scaled"] = [
        dict(
            level=j, slopes=[SIDE * v["slope"] for v in count_flag.panel(j)["records"]]
        )
        for j in (4, 8)
    ]
    return r


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

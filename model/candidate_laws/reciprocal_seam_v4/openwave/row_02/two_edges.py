"""Two edge curvatures from a prepared signed current at one native contact."""

from hashlib import sha256
import json
from math import cos, sin, pi, sqrt, hypot
from pathlib import Path

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE
from ...research.free_records.box import cli
from . import staggered as s

SOURCE = Path(s.__file__).with_suffix(".json")
ERROR = 1e-7
ANGLES = (pi / 3, 2 * pi / 3, pi / 2)


def prepare(f, k, sign):
    """Incoming spinor at the second rotation, expressed in the native port basis."""
    d = (6 * f + 9) / PHASE_DENOMINATOR
    w = hypot(RATE, d / 2)
    theta = np.angle(complex(cos(w), d * sin(w) / (2 * w)))
    beta = 2 * (d + theta)
    t = 1j * RATE * sin(w) / w
    c = sqrt(1 - abs(t) ** 2)
    z = -np.exp(1j * (k + beta))
    a = np.array([[c, t], [t, c]])
    b = np.array([[c, t / z], [t * z, c]])
    phases = np.diag(np.exp(1j * np.array([beta, -beta])))
    values, vectors = np.linalg.eig(phases @ b @ a)
    j = np.flatnonzero(sign * values.imag < 0).item()
    even, odd = a @ vectors[:, j]
    return np.array([odd, z * even]) * np.exp(0.5j * theta * np.array([1, -1]))


def ports(sector, positions, pair):
    """Before and after frequencies at holder 40. Also mark the incoming side."""
    left, right = [np.flatnonzero(positions == i).item() for i in (11, 12)]
    v = np.zeros(len(positions), complex)
    v[[left, right]] = pair
    out = sector.evolve(1, v)
    assert abs(np.linalg.norm(out[[left, right]]) - 1) < 1e-13
    # A fair random sign on one input removes precisely its cross terms.
    v[left] *= -1
    marked = (abs(out[right]) ** 2 + abs(sector.evolve(1, v)[right]) ** 2) / 2
    return [float(y) for y in (abs(v[right]) ** 2, abs(out[right]) ** 2, marked)]


def current(row, error=ERROR):
    before, after, _ = row
    j = after - before
    if not 2 * error < j < 1 - 2 * error:
        raise ValueError("Unresolved positive current")
    return j - 2 * error, j + 2 * error


def infer(first, second):
    """Two positive directed contact contrasts only. No dispersion parameters."""
    intervals = []
    for row in (first, second):
        lo, hi = current(row)
        intervals.append([0.75 * (1 / v**2 - 1) for v in (hi, lo)])
    (a, b), (c, d) = intervals
    masses = []
    for low, high in ((3 * a - d, 3 * b - c), (3 * c - b, 3 * d - a)):
        if low <= 0:
            raise ValueError("Unresolved positive edge inertia")
        masses.append([sqrt(low / 2), sqrt(high / 2)])
    forecast = [1 / sqrt(1 + (x + y) / 2) for x, y in ((b, d), (a, c))]
    return dict(near=masses[0], far=masses[1], predicted_middle=forecast)


def read(mounted=False):
    data = json.loads(SOURCE.read_bytes())
    info, links = s.wiring(mounted)
    assert data["manifest_sha256"] == info["manifest_sha256"]
    assert list(s.PATH) == data["path"] and s.PATH[11:13] == (43, 40)
    rows = {}
    for f in (-1, 0):
        sector, positions, _ = s.book(links, f)
        assert (43, 40) in [sector.edges[i] for i in sector.layers[0]]
        assert len(sector.layers) == 6
        positive, negative = [
            [ports(sector, positions, prepare(f, k, sign)) for k in ANGLES]
            for sign in (1, -1)
        ]
        # Separate calibration from sharp returns at holder 40.
        raw = data["panels"][str(f)]
        order = [s.PATH.index(a) for a, b in sector.edges]
        assert raw["order"] == order
        line = s.infer(*raw["home"][:2], order)
        lo, hi = line["crossing"]
        x, y = line["half_gap"]
        rows[str(f)] = dict(
            positive=positive,
            negative=negative,
            currents=infer(*positive[:2]),
            sharp_curvature=line["kinetic_inertia"],
            phase_over_p=[x / hi, y / lo],
            sine_over_p=[2 * sin(x / 2) / hi, 2 * sin(y / 2) / lo],
        )
    return dict(
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        manifest_sha256=info["manifest_sha256"],
        holders=[43, 40],
        absolute_error=ERROR,
        radians=list(ANGLES),
        panels=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)

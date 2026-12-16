"""Six paired curvature readings from the first five screen columns."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np

from . import screen_inputs as source
from .screen_area import AXES, lattice

OUT = Path(__file__).with_suffix(".json")
PAIRS = list(combinations(range(1, 5), 2))
PLUS = [2631, 1642, 7474, 972, 7476, 3749]
OPPOSITE = [12, 74, 103, 6, 883, 42]
NORMAL = np.array([1, 2, 3]) / np.sqrt(14)


def blank(data):
    """One set of signed registered corners and the other home's squared chords."""
    sites, ends = lattice(data)
    ids = data["ids"]
    ix = [ids.index(j) for j in data["refs"] + PLUS + OPPOSITE]
    assert np.array_equal(sites[ix[:5]], ends[:5])
    for k, (i, j) in enumerate(PAIRS):
        target = ends[i] + ends[j]
        assert np.array_equal(sites[ix[k + 5]], target)
        assert np.array_equal(-2 * sites[ix[k + 11]], target)
    raw = np.array(data["ratios"]) @ np.array([1, 1j, 0, 0]) / data["digits"]
    w = (raw**-2 - 1) / (1 / raw[0] - 1)
    lengths = (w.real / w.imag - 0.5)[np.array(data["columns"])[ix]]
    return sites[ix] * np.sqrt(AXES) / 2, lengths / lengths[2, 0]


def contrasts(d):
    """Analogous tests with opposite curvature signs on two registered corners."""
    out = []
    for k, (i, j) in enumerate(PAIRS):
        p, t = d[5 + k], d[11 + k]
        base = d[i, 0] + d[j, 0]
        out.append(
            [
                base - p[0] - d[i, j] + p[i] + p[j],
                4 * (base + 2 * t[0]) - d[i, j] - 2 * (t[i] + t[j]),
            ]
        )
    return np.array(out).T


def recover(section):
    """Unit-scale wedges in order XY, XZ, XW, YZ, YW, ZW."""
    z, y, yz, x, xz, xy = section
    u = (4 * x + 4 * y - xy) / 8
    v = (9 * x + 4 * z - xz) / 12
    w = (9 * y + 4 * z - yz) / 12
    curvature = np.array([[x, u, v], [u, y, w], [v, w, z]]) / np.sqrt(
        np.outer([1, 3, 3], [1, 3, 3])
    )
    return np.trace(curvature) * np.eye(3) - curvature


def product(sites, t):
    """Exact space form of curvature t times a line, with a moving station."""
    x = sites.copy()
    x[2, 0] += t
    along = x @ NORMAL
    plane = x - np.outer(along, NORMAL)
    radii = np.linalg.norm(plane, axis=1)
    dirs = plane / np.where(radii == 0, 1, radii)[:, None]
    cos, sin, arc = (
        (np.cos, np.sin, np.arccos) if t > 0 else (np.cosh, np.sinh, np.arccosh)
    )
    a = np.sqrt(abs(t)) * radii
    law = np.outer(cos(a), cos(a)) + np.sign(t) * np.outer(sin(a), sin(a)) * (
        dirs @ dirs.T
    )
    angle = arc(law.clip(-1, 1) if t > 0 else law.clip(1, None))
    return (angle**2 / abs(t) + np.subtract.outer(along, along) ** 2)[:, :5]


def synthetic(sites):
    def derivative(t):
        return (product(sites, t) - product(sites, -t)) / (2 * t)

    d = (4 * derivative(0.001) - derivative(0.002)) / 3
    a, b = contrasts(d)
    return recover(-3 * a), recover(1.5 * b), 3 * (d[1, 0] + d[2, 0] - d[1, 2])


def receipt():
    data = source.read()
    x, d = blank(data)
    residuals = contrasts(d)
    p, z, naive = synthetic(x)
    target = np.eye(3) - np.outer(NORMAL, NORMAL)
    return dict(
        run=data["run"],
        manifest=data["manifest_sha256"],
        extract=source.EXTRACT,
        homes=data["observers"],
        anchors=data["refs"],
        plus=PLUS,
        opposite=OPPOSITE,
        blank_residual_max=np.max(abs(residuals), axis=1).tolist(),
        synthetic=dict(
            ricci=p.tolist(),
            scalar=float(np.trace(p)),
            max_entry_error=[float(np.max(abs(m - target))) for m in (p, z)],
            naive_xy=float(naive),
            correct_xy=27 / 14,
        ),
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))

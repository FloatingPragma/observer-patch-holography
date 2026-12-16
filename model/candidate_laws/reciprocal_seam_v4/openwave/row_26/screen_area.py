"""One pair tetrahedron and a fixed-volume control on the same finite survey."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np

from . import screen_inputs as source

OUT = Path(__file__).with_suffix(".json")
AXES = np.array([3, 1, 1])
POLE = np.array([18, 19, 6])


def lattice(data):
    """Twice the offsets in axes of lengths sqrt(3),1,1."""
    bank = np.array(data["bank"])
    gram = np.eye(3) + (np.eye(3) - 1) / np.sqrt(5)
    np.testing.assert_allclose(bank @ bank.T, gram, atol=2e-13, rtol=0)
    signed = np.asarray(data["signs"])
    assert np.all(abs(signed[:, :, 2]) == 1)
    assert np.all(signed[:, :, 2] == -signed[:, :, 3])
    arrivals = np.where(signed[:, :, 2] == 1, signed[:, :, 0], signed[:, :, 1])
    names = np.vstack([data["pairs"][0], arrivals])
    np.testing.assert_array_equal(np.sort(names, axis=1), data["pairs"])
    routes = np.asarray(data["routes"])
    legs = routes[np.searchsorted(routes[:, 0], names)]
    np.testing.assert_array_equal(legs[:, :, 0], names)
    u, v, w = legs[:, :, 1:].transpose(2, 0, 1)
    assert np.all(u + v + w == 1) and np.all(w[:, 0] == w[:, 1])
    y = u - v
    avg, gap = y.sum(axis=1), abs(y[:, 0] - y[:, 1])
    assert np.all(avg % 2 == 0) and np.all(gap % 2 == 0)
    coords = np.column_stack([-w[:, 0], avg // 2, gap // 2])
    refs = [data["ids"].index(j) for j in data["refs"]]
    ends = np.vstack([coords[refs], coords[refs[-1]]])
    ends[-1, 2] *= -1
    return coords - coords[0], ends - coords[0]


def check_optics(data, sites, ends):
    """First ratio only. Use the second transverse reference as one length."""
    z = np.array(data["ratios"]) @ np.array([1, 1j, 0, 0]) / data["digits"]
    s = 1 / z[0] - 1
    assert s == -1 + 2j
    w = (z**-2 - 1) / s
    b = w.imag / s.imag
    value = w.real / (2 * b) - 0.5
    ix = np.column_stack([data["columns"], data["reverse_last"]])
    target = ((sites[:, None] - ends) ** 2 @ AXES) / 4
    unit = value[ix[data["ids"].index(1631), 0]]
    error = abs(value[ix] / unit - target)
    assert error.max() < 7e-8
    return float(error.max())


def clearance(sites, ends):
    """Squared shortest distance to the finite segments by integer arithmetic."""
    v = sites[:, None] - ends
    w = 2 * POLE - 37 * ends
    assert np.max(abs(v)) <= 84 and np.max(abs(w)) < 2300
    norm = (v**2) @ AXES
    assert norm.max() < 4 * 42**2
    den = np.maximum(1, norm)
    dot = (w * v) @ AXES
    u = np.clip(dot, 0, 37 * den)
    num = (w**2 @ AXES) * den - 2 * dot * u + u**2
    den = den * 74**2
    # num ≤ (5·2300²)·(4·42²), so both products fit in signed int64.
    assert np.all(num * 500**2 > den * 11**2)
    assert np.all(num * 120472 >= den * 63)
    i, j = np.unravel_index(np.argmin(num / den), den.shape)
    return int(i), int(j), Fraction(int(num[i, j]), int(den[i, j]))


def surfaces(anchors, shear):
    pts = anchors.copy()
    pts[:, 1] += shear * pts[:, 0]
    vectors = []
    for i in range(4):
        x, y, z = np.delete(pts, i, axis=0)
        vectors.append(np.cross(y - x, z - x) / 2)
    areas = np.array(vectors)
    screens = abs(areas[:, 2, None] - areas[:, 1, None] * np.array([-1, 1]))
    return dict(
        shear=shear,
        volume=float(abs(np.linalg.det(pts[1:] - pts[0])) / 6),
        area=float(np.linalg.norm(areas, axis=1).sum()),
        plane_totals=screens.sum(axis=0).tolist(),
        xy_square=float(np.sum((pts[1] - pts[2]) ** 2)),
    )


def receipt():
    data = source.read()
    sites, ends = lattice(data)
    residual = check_optics(data, sites, ends)
    i, j, gap = clearance(sites, ends)
    refs = ends[:4] * np.sqrt(AXES) / 2
    return dict(
        run=data["run"],
        digest=source.EXTRACT,
        observers=data["observers"],
        anchors=data["refs"],
        segment_count=len(sites) * len(ends),
        maximum_squared_discrepancy_ceiling=7e-8,
        checked=bool(residual < 7e-8),
        closest=[data["ids"][i], data["refs"][min(j, 4)], j == 5],
        minimum_square=[gap.numerator, gap.denominator],
        tetrahedra=[surfaces(refs, t) for t in (0, -0.01, 0.01)],
    )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))

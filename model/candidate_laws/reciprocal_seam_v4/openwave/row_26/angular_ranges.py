"""A local ten-length check of the CD angular response, using endpoint tangents."""

import json
from pathlib import Path

import numpy as np

from . import exchange_form, range_precision, spot_metric, tetra_ranges

OUT = Path(__file__).with_suffix(".json")
RADII = (0.02, 0.01, 0.005, 0.0025, 0.00125)
MODES = ("chord", "ambient_arc", "intrinsic")
EPS = 1e-14


def calibration(p, reflected=False):
    raw = json.loads(exchange_form.OUT.read_bytes())

    def form(name):
        k = raw[name]
        return (np.array(k["real"]) + 1j * np.array(k["imag"])) / raw["denominator"]

    launch = spot_metric.settings()
    if reflected:
        base = form("initial") + form("derivative") / 3
        z = np.array([0, 0, 0, -1, 1])
        launch = launch @ (np.eye(5) - 2 * np.outer(z, z @ base) / (z @ base @ z)).T
    b = (launch.conj() @ (form("initial") + p * form("derivative")) @ launch.T).real
    return np.linalg.cholesky((b + b.T) / 2)


def point(x, factor):
    """Unit response and its three tangent rows."""
    y = spot_metric.feature(x) @ factor
    norm = np.linalg.norm(y)
    y /= norm
    j = np.column_stack((np.zeros(3), np.eye(3), 2 * x)) @ factor
    return y, (j - np.outer(j @ y, y)) / norm


def squares(y, jac):
    """Two ambient controls and the local geodesic expansion on the image."""
    d = tetra_ranges.chords(y)
    normal = np.zeros_like(d)
    for i, j in enumerate(jac):
        delta = y - y[i]
        projected = np.linalg.solve(j @ j.T, j @ delta.T).T @ j
        normal[i] = np.sum((delta - projected) ** 2, axis=1)
    intrinsic = d + (normal + normal.T) / 6
    return d, (2 * np.arcsin(np.sqrt(d) / 2)) ** 2, intrinsic


def survey(factor, radius, directions=tetra_ranges.U):
    x = spot_metric.CENTRE
    _, j = point(x, factor)
    frame = np.linalg.cholesky(j @ j.T)
    rim = x + radius * np.linalg.solve(frame.T, directions.T).T
    points = [point(z, factor) for z in np.vstack((x, rim))]
    y, jac = map(np.array, zip(*points, strict=True))
    return [tetra_ranges.infer(table, abs(radius)) for table in squares(y, jac)]


def panel(p, reflected=False):
    factor = calibration(p, reflected)
    steps = []
    prev = None
    for r in RADII:
        both = [survey(factor, t) for t in (r, -r)]
        assert all(range_precision.positive_weights(s[-1], EPS) for s in both)
        values = np.array([[m["scalar"] for m in s] for s in both])
        mean = values.mean(axis=0)
        steps.append(
            dict(
                radius=r,
                corrected_plus_minus=values[:, -1].tolist(),
                means=mean.tolist(),
                combined=None if prev is None else ((4 * mean - prev) / 3).tolist(),
            )
        )
        prev = mean
    return dict(odd=p, steps=steps)


def combined_error(r):
    single = range_precision.scalar_error
    return (4 * single(r, EPS) + single(2 * r, EPS)) / 3


def report():
    raw = json.loads(exchange_form.OUT.read_bytes())
    return dict(
        manifest_sha256=raw["manifest_sha256"],
        receiver="CD",
        cut=12,
        scope="Numerical tetrahedral scalar on the normalized colour response.",
        order=MODES,
        panels=[panel(p) for p in (1 / 6, 1 / 3, 1 / 2)],
        reflected=[panel(p, True) for p in (1 / 6, 1 / 3, 1 / 2)],
        final_squared_error=EPS,
        combined_bounds={str(r): combined_error(r) for r in RADII[1:]},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

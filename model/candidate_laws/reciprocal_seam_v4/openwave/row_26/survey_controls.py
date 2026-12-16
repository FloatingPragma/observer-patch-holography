"""Geodesic controls on the registered panels. All deformations are synthetic."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from flint import arb, ctx

from . import survey_rank as sr

OUT = Path(__file__).with_suffix(".json")
PANELS = ("123456Y", "123456Z", "12356XY")
# Velocity in units of r, in the orthonormal frame. Listed as twice its value.
TWICE = dict(
    zip(
        "123456XYZ",
        [
            (1, -1, 2),
            (0, 2, -1),
            (-2, 1, 0),
            (2, 1, -2),
            (0, -2, 1),
            (-1, 2, 2),
            (2, 0, 1),
            (1, -1, -1),
            (-2, 0, -1),
        ],
        strict=True,
    )
)
# The extra line in the product control is tilted in all three coordinates.
AXIS = (1, -2, 3)
CASES = (("flat", 0, 0), ("ball", 1, 6), ("ball", -1, -6), ("product", 1, 2))


def dot(v, w):
    return sum(a * b for a, b in zip(v, w, strict=True))


def panel(names):
    """Build the positive square root of the specified Gram independently."""
    x, weights = sr.survey(names)
    h = 1 / arb(5).sqrt()
    a, b = (1 + h).sqrt(), (1 - 2 * h).sqrt()
    xyz = [[a * int(t) + (b - a) * int(sum(row)) / 3 for t in row] for row in x]
    _, diag, off = sr.exact(names)

    def rational(v):
        return arb(int(v.p)) / int(v.q)

    w = [rational(d) - h * rational(e) for d, e in zip(diag, off, strict=True)]
    np.testing.assert_allclose([float(q) for q in w], weights, atol=2e-14, rtol=0)
    return xyz, w, a**4 * b**2


def distances(x, names, r, t, kind, k):
    """Squared geodesics by the spherical / hyperbolic cosine law."""
    axis = [v / arb(14).sqrt() for v in AXIS]

    def point(name, row):
        y = [r * (z + t * v / 2) for z, v in zip(row, TWICE[name], strict=True)]
        axial = dot(axis, y) if kind == "product" else arb(0)
        plane = [z - axial * e for z, e in zip(y, axis, strict=True)]
        return plane, dot(plane, plane).sqrt(), axial

    def distance(a, b):
        x, u, axial = a
        y, v, m = b
        c = k * t
        if not k:
            return sum((z - w) * (z - w) for z, w in zip(x, y, strict=True))
        norm = abs(c).sqrt()
        angle = dot(x, y) / (u * v)
        a, b = norm * u, norm * v
        if c > 0:
            z = a.cos() * b.cos() + a.sin() * b.sin() * angle
            d = z.acos()
        else:
            z = a.cosh() * b.cosh() - a.sinh() * b.sinh() * angle
            d = z.acosh()
        return d**2 / abs(c) + (axial - m) * (axial - m)

    points = [point(name, row) for name, row in zip(names, x, strict=True)]
    return [distance(a, b) for a, b in combinations(points, 2)]


def slope(x, names, r, t, kind, k):
    plus = distances(x, names, r, t, kind, k)
    minus = distances(x, names, r, -t, kind, k)
    return [(a - b) / (2 * t) for a, b in zip(plus, minus, strict=True)]


def check(names, radius):
    x, w, det = panel(names)
    r = arb(radius)
    factor = -6 / (det * r**4)
    records = []
    for kind, k, truth in CASES:
        values = []
        for h in ("0.002", "0.001"):
            slopes = slope(x, names, r, arb(h), kind, k)
            result = factor * dot(w, slopes)
            assert result.rad() < arb("1e-22")
            values.append(result)
        extra = (4 * values[-1] - values[0]) / 3
        assert abs(values[-1] - truth) < arb(".005201")
        assert abs(extra - truth) < arb("1.6e-9")
        if not k:
            assert all(abs(z) < arb("1e-45") for z in values)
        records.append(
            dict(
                model=kind,
                section_rate=k,
                scalar_rate=truth,
                estimates=list(map(float, values)),
                fine_error=float(abs(values[-1] - truth)),
                extrapolated=float(extra),
            )
        )
    return dict(
        radius=radius,
        absolute_slope_gain=float(abs(factor) * sum(map(abs, w))),
        controls=records,
    )


def report():
    with ctx.workprec(192):
        return dict(
            manifest=json.loads(sr.pv.guide.guide.OUT.read_bytes())["manifest"],
            scope="Supplied geodesic and motion controls on 1235",
            steps=[0.002, 0.001],
            panels={
                names: [check(names, r) for r in (".02", ".04")] for names in PANELS
            },
        )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

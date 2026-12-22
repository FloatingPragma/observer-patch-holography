"""Exact moment derivatives for a statistical volume at home 110."""

from fractions import Fraction as F
import json
from math import hypot, log, sqrt

import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import cross, matched, volume_run


def det(a):
    if len(a) == 1:
        return a[0, 0]
    return sum(
        (-1) ** j * a[0, j] * det(np.delete(a[1:], j, axis=1)) for j in range(len(a))
    )


def moment(points, derivatives):
    # Coordinates are the reported binary64 readings interpreted as rationals.
    centered = points - points.sum(0) / F(len(points))
    cov = (centered.T @ centered) / F(len(points))
    value = det(cov)
    if value <= 0:
        raise ValueError("degenerate metric")
    row = []
    for w in derivatives:
        if sum(w) != 0:
            raise ValueError("changing total probability")
        diff = (centered.T * w) @ centered
        slope = 0
        for j in range(len(cov)):
            part = cov.copy()
            part[j] = diff[j]
            slope += det(part)
        row.append(slope / (2 * value))
    return value, np.array(row, dtype=object)


def tangent(raw, gain, equal):
    p = np.array([F(float(v)) for v in raw.flat], dtype=object).reshape(24, 3)
    corrected = p - gain.reshape(24, 3).astype(int)
    # Project away the common direction. Coordinates 0 and 2 span
    # the resulting plane with Euclidean area factor sqrt(3).
    plane = corrected - corrected.sum(1)[:, None] / F(3)
    df = np.tile([F(1 if e else -1, 12) for e in equal], 3)
    dx = np.repeat([F(-1, 8), F(1, 8), F(0)], 8)
    dy = np.repeat([F(-1, 8), F(0), F(1, 8)], 8)
    v2, v = moment(p, [df, dx, dy])
    a2, a = moment(plane[:, [0, 2]], [df, dx, dy])
    determinant = v[1] * a[2] - v[2] * a[1]
    lengths = [hypot(float(v[j]), float(a[j])) for j in (1, 2)]
    sine = abs(float(determinant)) / np.prod(lengths) if min(lengths) > 0 else 0.0

    def report(t):
        unit = t / max(map(abs, t))
        return dict(
            direction=list(map(float, unit)),
            dlogV=float(v @ unit),
            dlogA=float(a @ unit),
            dS=-log(2) * float(unit[0]),
        )

    resolved = bool(determinant and sine > 1e-4 and min(lengths) > 1e-10)
    directions = {}
    if resolved:
        hold_f = np.array([F(0), v[2], -v[1]], dtype=object)
        hold_both = np.array(
            [determinant, v[2] * a[0] - v[0] * a[2], v[0] * a[1] - v[1] * a[0]],
            dtype=object,
        )
        if v @ hold_f or v @ hold_both or a @ hold_both:
            raise ValueError("rational cancellation")
        directions = dict(fixed_entropy=report(hold_f), fixed_area=report(hold_both))
    return dict(
        volume=sqrt(float(v2)),
        area=sqrt(float(3 * a2)),
        dlogV=list(map(float, v)),
        dlogA=list(map(float, a)),
        determinant=float(determinant),
        exact=str(determinant),
        sine=sine,
        lengths=lengths,
        resolved=resolved,
        **directions,
    )


def evaluate(data, seals):
    head = json.loads(data[0]["header"].item())
    mesh, d, c, sites, _ = cross.geometry(head)
    v = abs(c)
    dist = shortest_path(v @ v.T, directed=False, unweighted=True)
    faces = np.array(head["faces"])
    rings = np.unique(faces[[104, 105, 107, 242, 109, 110]])
    choices = []
    for i in range(len(mesh.pair)):
        g = v[:, i] > 0
        if (
            dist[rings][:, g].min() >= 3
            and dist[30, g].min() == 3
            and dist[[64, 66, 151]][:, g].min() > 3
        ):
            choices.append(i)
    if max(choices, key=lambda i: abs(cross.standard(data[0])[i])) != 436:
        raise ValueError("wrong control")
    base = data[:8]
    seams = [173, 171, 470]
    sign = d[110, seams]

    def take(panel, k):
        return np.stack([p[k] for p in panel])

    def o4(panel):
        return (take(panel, "lo")[:, 3] + take(panel, "hi")[:, 3]) / 2

    def gain(panel):
        return take(panel, "gain4")[:, seams] * sign

    def raw(panel):
        return take(panel, "opening5")[:, seams] * sign

    def check(panel):
        _, p, q = matched.detector(
            110,
            d,
            c,
            6 / abs(c).sum(1),
            take(panel, "rate")[:, 3],
            take(panel, "gain4"),
            o4(panel),
            take(panel, "opening5"),
            take(panel, "closing4"),
        )
        return (
            np.linalg.matrix_rank(p, tol=1e-9) == 3
            and np.linalg.matrix_rank(q, tol=1e-9) == 2
        )

    if not check(base):
        raise ValueError("base rank")
    selected = [base]
    rows = []
    steps = volume_run.run.STEPS[1:]
    for i, (edge, dose) in enumerate([(e, u) for e in [408, 436] for u in steps], 1):
        panel = data[8 * i : 8 * i + 8]
        tests = []
        for before, now in zip(base, panel, strict=True):
            z = cross.standard(before)
            z[edge] *= 1 + dose
            np.testing.assert_allclose(cross.standard(now), z, rtol=0, atol=1e-13)
            tests.append(cross.history(before, now, d, sites, faces))
        prefix = all(all(row.values()) for row in tests)
        common = np.array_equal(o4(base)[:, seams], o4(panel)[:, seams])
        same_gain = np.array_equal(gain(base), gain(panel))
        eligible = bool(prefix and common and same_gain and check(panel))
        chosen = eligible and len(selected) == (1 if edge == 408 else 2)
        if chosen:
            selected.append(panel)
        rows.append(
            dict(
                edge=edge,
                d=dose,
                prefix=prefix,
                opening=common,
                gain=same_gain,
                eligible=eligible,
                chosen=chosen,
            )
        )
    if len(selected) != 3:
        raise ValueError("missing panel")
    combined = [r for panel in selected for r in panel]
    # Use common offsets across backgrounds. The local impulse from 4
    # predicts all changes relative to the single first record.
    detector, _, corrected = matched.detector(
        110,
        d,
        c,
        6 / abs(c).sum(1),
        take(combined, "rate")[:, 3],
        take(combined, "gain4"),
        o4(combined),
        take(combined, "opening5"),
        take(combined, "closing4"),
    )
    eq = np.isin(take(base, "word")[:, 2, 105, 2], [0, 40])
    if not all(len(np.unique(raw(panel).round(10), axis=0)) == 4 for panel in selected):
        raise ValueError("wrong supports")
    return dict(
        rows=rows,
        candidates=choices,
        matched_error=detector["error"],
        sum_error=matched.norm(corrected.sum(1)),
        point_order=["f", "x408", "y436"],
        result=tangent(raw(combined), gain(combined), eq),
        receiver110=[s["local_sha256"] for s in seals],
    )


def report(replay=False):
    return evaluate(*zip(*volume_run.read(replay)))


if __name__ == "__main__":
    print(json.dumps(report(True), indent=1, allow_nan=False))

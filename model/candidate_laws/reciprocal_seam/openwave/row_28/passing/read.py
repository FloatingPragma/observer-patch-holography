"""A passing light pulse. Keep clock calibration separate from event order."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import acosh, atan2, degrees, exp, sin, sqrt, tan
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.aperture_distance import (
    flashes as f,
)

HERE = Path(__file__).resolve().parent
CHAIN = (45, 26, 56, 107)
ENDS = (149, 147)
SIDE = F(1, 10**10)
CHORD = F(44, 10000)


def ratio(moments, error=F(0)):
    parts = []
    for i, j in ((0, 1), (2, 3), (0, 2), (1, 3)):
        lo, hi = f.sine(moments[i], moments[j])
        assert lo > error
        parts.append((lo - error, hi + error))
    a, b, c, d = parts
    return a[0] * b[0] / c[1] / d[1], a[1] * b[1] / c[0] / d[0]


def bearing(m):
    return atan2(sqrt(3) * float(m[1]), float(m[0]))


def forecast(first_four):
    """Only the first four directions enter. Reports 2, 6, 8, 10. Forecast 12."""
    if len(first_four) != 4:
        raise ValueError("Use four marks")
    theta = list(map(bearing, first_four))
    assert all(a > b for a, b in zip(theta, theta[1:]))
    lo, hi = ratio(first_four)
    assert 0 < lo <= hi < F(1, 3)
    x = float((lo + hi) / 2)
    h = acosh((1 / x - 1) / 2) / 2
    q = exp(2 * h)
    # Forward-realize the sightings. Scale conformal time to 1 at first arrival.
    beta, gamma = ((theta[0] - a) / 2 for a in theta[1:3])
    factor = (q**3 - q**2) / (q**2 - 1)
    alpha = 2 * atan2(
        sin(gamma), sin(gamma) / tan(gamma) - sin(gamma - beta) / sin(beta) / factor
    )
    b = (q**2 - 1) * sin(alpha / 2) * sin(alpha / 2 - beta) / sin(beta)
    origin = 1 - b / tan(alpha / 2)
    assert 0 < b < sin(alpha) and 0 < alpha < 3.142
    angles, emitted = [], []
    for j in (0, 2, 3, 4, 5):
        eta = q**j
        v = eta - origin
        u = (v**2 - b**2) / (2 * v)
        instant = origin + u
        assert 0 < instant < eta and abs(instant + sqrt(u**2 + b**2) - eta) < 1e-10
        emitted.append(instant)
        angles.append(theta[0] - alpha + atan2(b, u))
    assert max(abs(a - z) for a, z in zip(angles, theta)) < 1e-10
    return dict(
        first_ratio=x,
        conditional_H_per_report=h,
        impact=b,
        offset=origin,
        secondary_emission_times=emitted,
        forward_degrees=list(map(degrees, angles)),
        predicted_second_ratio=x / (1 + x),
    )


def record(root=None):
    source, cols, n, depth, *_ = f.pilot.geometry(root)
    sides = f.pilot.signs(cols)
    points = (*CHAIN, *ENDS)
    rings = {j: f.sky.rim(cols[j], n[j]) for j in (2, *points)}
    assert all(len(row) == 6 for row in rings.values())
    assert f.pilot.HOME in {u for e in rings[2] for u in e}
    assert max(depth) == 12 and max(depth[i] for i in rings) == 6
    for last in ENDS:
        assert len({u for i in (2, *CHAIN, last) for e in rings[i] for u in e}) == 36

    def transfer(j, targets, sign=1):
        field = {e: sign * w for e, w in cols[j].items()}
        z = {}
        for t, nxt in enumerate(f.pilot.direct(cols, n, field, 6), 1):
            assert all(len(sides[e]) == 2 for e, val in field.items() if val)
            for k in targets:
                assert not any(e in cols[j] for e in rings[k])
                row = tuple(-cols[k][e] * nxt.get(e, F(0)) for e in rings[k])
                if k not in z and any(row):
                    assert max(map(abs, row)) > 2 * SIDE
                    z[k] = (t, row)
            field = nxt
        assert len(z) == len(targets)
        return z

    paths = {}
    for j in points:
        targets = [2, *points[points.index(j) + 1 :]] if j in CHAIN else [2]
        paths[j] = transfer(j, targets)
        ctrl = transfer(j, targets, -1)
        assert all(
            ctrl[i] == (t, tuple(-v for v in r)) for i, (t, r) in paths[j].items()
        )
    t = {CHAIN[0]: 0, **{i: paths[CHAIN[0]][i][0] for i in points[1:]}}
    for last in ENDS:
        assert all(
            t[b] - t[a] == paths[a][b][0] for a, b in combinations((*CHAIN, last), 2)
        )
    slots = [t[i] + paths[i][2][0] for i in points]
    assert slots == [2, 6, 8, 10, 12, 12]
    m = [f.moment(paths[j][2][1]) for j in points]
    assert tuple(81 * x for x in m[-1]) == m[2]
    assert (
        min(f.dot(x, x) for x in m) * (1 - (1 - CHORD**2 / 2) ** 2) > (12 * SIDE) ** 2
    )
    result = forecast(m[:4])
    assert (
        min(f.dot(x, x) for x in m[:4]) * (1 - (1 - (CHORD / 40) ** 2 / 2) ** 2)
        > (12 * SIDE) ** 2
    )
    first = ratio(m[:4], CHORD / 40)
    assert first[1] < F(1, 3)
    prediction = tuple(x / (1 + x) for x in first)
    test = ratio(m[1:5], CHORD)
    assert test[0] > F(1, 4) > prediction[1]
    separation = f.sine(m[4], m[5])
    assert separation[0] > CHORD
    return dict(
        release=source["release"],
        manifests=source["manifests_sha256"],
        survey_sha256=source["ports_sha256"],
        home=f.pilot.HOME,
        launches=points,
        rims=rings,
        first_reports=paths,
        launch_offsets=t,
        receive=slots,
        moment=m,
        degrees=[degrees(bearing(x)) for x in m],
        forecast=result,
        second_ratio=float(ratio(m[1:5])[0]),
        side_error=SIDE,
        unit_chord_error=CHORD,
        first=first,
        predicted=prediction,
        second=test,
        endpoint_half_chord=separation,
        intervals=[list(map(float, r)) for r in [first, prediction, test, separation]],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), default=str, indent=2))

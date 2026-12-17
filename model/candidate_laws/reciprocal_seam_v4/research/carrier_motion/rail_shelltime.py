"""2a to 2b. Field-write ranges after the six-positive BK/DL pulse."""

import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import sqrt

from ...openwave.row_26 import free_return as fr

STATIONS = (3, 5, 8, 9, 10, 11)
EXTERIOR = (5, 9, 10, 11)
THRESHOLD = F(1, 500)


def prepare(t):
    p, (e, _) = fr.launch(t)
    g = p.chart

    def face(i):
        x, k = p.faces["apertures"][i][0]
        return g.face(x, g.rows[x][k])

    ix = {i: face(i) for i in STATIONS}
    endpoints = set().union(*p.pairs)
    assert all(g.area[f] == 1 for f in ix.values())
    for i in EXTERIOR:
        assert endpoints.isdisjoint(set().union(*g.boundary[ix[i]]))
    # z at write four requires three additional layers of initial curls.
    ring = set(ix.values())
    for _ in range(3):
        ring = {g.face(b, a) for i in ring for a, b in g.boundary[i]}
    return p, ix, e


def stopped(p, e, active):
    g = p.chart
    z = [F()] * len(g.area)
    labels = {
        p.faces["homes"][x]: k for x, k in zip(fr.pw.ORDER, fr.TYPES, strict=True)
    }
    start = labels.copy()
    work = F()
    for s in (1, -1):
        e, z = fr.balance.step(g, (e, z))
        if active:
            for edge in p.pairs:
                old = e[edge]
                jump = fr.release(p, edge, e, labels)
                assert jump == s * (4 if edge == p.pairs[0] else -4)
                work += (
                    fr.pw.CHI
                    * jump
                    * (2 * old + jump - z[g.face(*edge)] + z[g.face(*edge[::-1])])
                )
    assert start == labels
    fr.check_charges(e, labels)
    return e, z, work


def survey(p, ix, state):
    g = p.chart
    base, z0, work = state

    def panel(station=None, sign=0):
        e, z = base.copy(), z0
        if station is not None:
            for d in g.boundary[ix[station]]:
                fr.outside.add(e, d, sign)
        rows = []
        for _ in range(2):
            e, z = fr.balance.step(g, (e, z))
            rows.append({i: z[j] for i, j in ix.items()})
        return rows

    blank = panel()
    raw = {}
    timings = {}
    for i in ix:
        minus, plus = panel(i, -1), panel(i, 1)
        raw[i] = []
        for j in ix:
            x = [a[j] - b[j] for a, b in zip(plus, blank, strict=True)]
            assert x == [b[j] - a[j] for a, b in zip(minus, blank, strict=True)]
            raw[i].append(x)
            if i != j:
                hit = next(k for k, v in enumerate(x) if abs(v) > THRESHOLD)
                assert all(v == 0 for v in x[:hit]) and x[hit] > 2 * THRESHOLD
                timings[i, j] = hit + 1
    assert all(timings[i, j] == timings[j, i] for i, j in timings)
    return raw, blank, timings, work


def geometry(timings, vertices):
    # Three opposite pairs, squared tetrahedron volume by the Gram determinant.
    a, b, c, d, e, f = (timings[u, v] for u, v in combinations(vertices, 2))
    A, B, C = a * a, b * b, c * c
    x, y, z = F(A + B - d * d, 2), F(A + C - e * e, 2), F(B + C - f * f, 2)
    determinant = A * B * C + 2 * x * y * z - A * z * z - B * y * y - C * x * x
    squares = []
    for i, j, k in combinations(vertices, 3):
        r, s, t = (timings[u, v] ** 2 for u, v in combinations((i, j, k), 2))
        squares.append(F(4 * r * s - (r + s - t) ** 2, 16))
    if determinant <= 0 or min(squares) <= 0:
        raise ValueError("No positive flat tetrahedron")
    area = sum(map(sqrt, squares))
    return {
        "vertices": list(vertices),
        "times": [a, b, c, d, e, f],
        "face_squares": list(map(str, squares)),
        "volume_square": str(determinant / 36),
        "area_per_volume_to_two_thirds": area / (float(determinant / 36) ** (1 / 3)),
    }


def make():
    archive = json.loads(fr.OUT.read_bytes())
    records = []
    baseline = None
    for r in archive["cases"]:
        t = r["t"]
        p, ix, start = prepare(t)
        row = {"t": t, "work": r["work"]}
        for label, active in [("parked", False), ("active", True)]:
            h, b, times, w = survey(p, ix, stopped(p, start, active))
            assert w == (F(r["work"]) if active else 0)
            if baseline is None:
                baseline = h
            assert baseline == h
            row[label] = [[str(s[i]) for i in STATIONS] for s in b]
        records.append(row)
    assert p.faces["runs"] == archive["manifests"]
    # The BK face 3 is the same distance from face 9 as 11 is.
    # If 5 is the midpoint of (3,11), their sum of squared distances
    # to 9 must be twice the square for 5 plus half the squared separation.
    assert times[3, 11] == 2 * times[3, 5] == 2 * times[5, 11]
    residual = (
        2 * times[5, 9] ** 2
        + times[3, 11] ** 2 // 2
        - times[3, 9] ** 2
        - times[11, 9] ** 2
    )
    assert residual == 2
    shapes = [geometry(times, v) for v in (EXTERIOR, (3, 5, 8, 9), (3, 5, 8, 10))]
    return {
        "scope": "2a and 2b. Simulated exact magnetic contrasts. Euclidean interpretation conditional on stationary common field-write scale.",
        "release": archive["release"],
        "manifests": archive["manifests"],
        "chart": p.reg["chart_sha256"],
        "work_sha256": sha256(fr.OUT.read_bytes()).hexdigest(),
        "stations": list(STATIONS),
        "darts": [list(p.chart.boundary[ix[i]][0]) for i in STATIONS],
        "blanks": records,
        "responses": [[list(map(str, x)) for x in baseline[i]] for i in STATIONS],
        "threshold": str(THRESHOLD),
        "shapes": shapes,
        "midpoint_failure": residual,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))

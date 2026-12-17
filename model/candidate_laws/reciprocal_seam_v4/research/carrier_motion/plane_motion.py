"""Infer pulse positions in two private charts using planar readings alone."""

import json
from itertools import combinations
from math import inf, nextafter

from mpmath.ctx_iv import MPIntervalContext

from .outer_check import read
from .registration import HERE, digest

iv = MPIntervalContext()
iv.dps = 32
SITES = 8
ANCHORS = [5, 6, 7]
FUTURE = [1, 4, 8]


def interval(z):
    return [nextafter(float(z.a), -inf), nextafter(float(z.b), inf)]


def center(z):
    return float(z.mid)


def complex_row(z):
    return [interval(z.real), interval(z.imag)]


def raw(v, digits):
    # 40 units per component on the stored decimal scale.
    return iv.mpc(*(iv.mpf([n - 40, n + 40]) / digits for n in v))


def sqrt_positive(z):
    x = iv.sqrt((abs(z) + z.real) / 2)
    if not x > 0:
        raise ValueError("unresolved pulse width")
    return iv.mpc(x, z.imag / (2 * x))


def dist2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return [x - y for x, y in zip(a, b, strict=True)]


def determinant(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def fit(points, values):
    # Solve the four reciprocal readings. Each inverse is a quadratic
    # with one common coefficient on the two squared coordinates.
    rows = [[x, y, x * x + y * y] for x, y in points]
    m = [sub(u, rows[0]) for u in rows[1:]]
    rhs = [v - values[0] for v in values[1:]]
    d = determinant(m)
    if 0 in d:
        raise ValueError("fourth receiver on the same circle")
    sol = []
    for j in range(3):
        t = [row.copy() for row in m]
        for row, v in zip(t, rhs, strict=True):
            row[j] = v
        sol.append(determinant(t) / d)
    linear = sol[:2]
    c = sol[-1]
    intercept = values[0] - dot(rows[0], sol)
    return intercept, linear, c


def coordinates(d):
    # First three local receivers define the planar axes.
    u = iv.sqrt(d[0][1])
    x = (u * u + d[0][2] - d[1][2]) / (2 * u)
    y = iv.sqrt(d[0][2] - x * x)
    if not y > 0:
        raise ValueError("unresolved planar triangle")
    pts = [[iv.mpf(0), iv.mpf(0)], [u, iv.mpf(0)], [x, y]]
    for j in range(3, SITES):
        a = (u * u + d[0][j] - d[1][j]) / (2 * u)
        b = (d[0][2] + d[0][j] - d[2][j] - 2 * x * a) / (2 * y)
        pts.append([a, b])
    for i, j in combinations(range(SITES), 2):
        assert 0 in (dist2(pts[i], pts[j]) - d[i][j])
    return pts


def calibrate(info, digits):
    pilot = info["pilots"]
    gain = raw(pilot["zero"][0], digits)
    odd = raw(pilot["zero"][1], digits) / 2
    clock = sqrt_positive(gain / raw(pilot["delayed"], digits))
    if not (1 in clock.real and clock.imag > 0):
        raise ValueError("mismatched time calibration")
    unit = clock.imag / pilot["lag"]
    d = [[iv.mpf(0) for i in range(SITES)] for j in range(SITES)]
    for (i, j), r in zip(combinations(range(SITES), 2), pilot["links"], strict=True):
        q = gain / raw(r, digits)
        if not (0 in q.imag and q.real > 1):
            raise ValueError("inconsistent beacon")
        d[i][j] = d[j][i] = q.real - 1
    return gain, odd, unit, coordinates(d)


def decode(points, gain, odd, row, digits):
    reciprocal = [gain / raw(v[0], digits) for v in row]
    a, ell, c = fit(points[:4], reciprocal)
    centre = [-q / (2 * c) for q in ell]
    # The first site alone supplies the normal sign and strength.
    vertical = raw(row[0][1], digits) / odd * reciprocal[0] ** 2 / (2 * c)
    g = vertical.imag
    age = sqrt_positive(a / c - dot(centre, centre) - vertical**2)
    alpha, t = age.real, age.imag
    x0 = [q.real for q in centre] + [vertical.real]
    b = [q.imag for q in centre] + [g]
    v = [z / alpha for z in b]
    delta = alpha**2 - dot(b, b)
    if not delta > 0:
        raise ValueError("unresolved subluminal centroid")
    return x0, b, alpha, t, v, c, delta


def forecast(row, points, gain, odd, wait):
    x, b, alpha, t, _v, c, _ = row
    out = []
    for p in points[:5]:
        s = (
            iv.mpc(alpha, t + wait) ** 2
            + sum(iv.mpc(p[i] - x[i], -b[i]) ** 2 for i in range(2))
            + iv.mpc(x[2], b[2]) ** 2
        )
        out.append(
            [
                complex_row(gain / (c * s)),
                complex_row(odd * 2 * iv.mpc(x[2], b[2]) / (c * s * s)),
            ]
        )
    return out


def frame(points):
    # Express each local chart in the common beacon frame.
    a, b, c = [points[j] for j in ANCHORS]
    x = sub(b, a)
    x = [u / iv.sqrt(dot(x, x)) for u in x]
    y = [-x[1], x[0]]
    side = dot(y, sub(c, a))
    if 0 in side:
        raise ValueError("missing orientation")
    if side < 0:
        y = [-u for u in y]
    return a, x, y


def transform(point, basis, hand, displacement=False):
    origin, x, y = basis
    v = point[:2] if displacement else sub(point[:2], origin)
    return [dot(v, x), dot(v, y), hand * point[2]]


def reader(info, digits):
    gain, odd, unit, points = calibrate(info, digits)
    rows = [decode(points, gain, odd, q, digits) for q in info["cases"]]
    return rows, (gain, odd, unit, points)


def make():
    data = read("plane_source")
    assert data["digits"] == 10**24
    result = {}
    # The first comparison fixes the relative normal convention.
    for lab, info in data["homes"].items():
        rows, cal = reader(info, data["digits"])
        gain, odd, unit, points = cal
        basis = frame(points)
        witness = rows[0][1][2]
        if 0 in witness:
            raise ValueError("missing signed orientation")
        hand = 1 if witness > 0 else -1
        reports = []
        for row in rows:
            x, _b, alpha, t, v, _c, delta = row
            path = []
            for k in [0, *FUTURE]:
                wait = unit * info["pilots"]["lag"] * k
                age = t + wait
                pos = [q + age * u for q, u in zip(x, v, strict=True)]
                variance_bound = 3 * delta + age * age * (1 - dot(v, v))
                path.append(
                    {
                        "step": k,
                        "own": list(map(interval, pos)),
                        "position": list(map(interval, transform(pos, basis, hand))),
                        "variance_max": interval(variance_bound)[1],
                        "signs": forecast(row, points, gain, odd, wait),
                    }
                )
            reports.append(
                {
                    "initial": list(map(interval, x)),
                    "width": interval(alpha),
                    "age": interval(t),
                    "velocity": list(map(interval, transform(v, basis, hand, True))),
                    "local_velocity": list(map(interval, v)),
                    "path": path,
                }
            )
        result[lab] = {
            "sites": [list(map(interval, p)) for p in points],
            "alignment": [list(map(interval, p)) for p in basis],
            "orientation": hand,
            "tick": interval(unit),
            "reference_mark": info["mark"],
            "records": reports,
        }
    return {"input": digest(HERE / "plane_source.json"), "homes": result}


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))

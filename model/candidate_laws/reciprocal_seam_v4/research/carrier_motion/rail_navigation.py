"""Two disjoint receiver groups read tagged scalar samples and light returns in a supplied chart.

The material template is from the eleven-home experiment. All clock and optical
readings are constructed here to test the inverse, independently of the decoder.
"""

import json
from math import acosh, atanh, cosh, sqrt

import numpy as np

from .rail_motion import BASIS, HERE, LABELS, digest, frame, read
from .rail_parallax import packet, s

SITES = LABELS[1:]
GROUPS = ("AJDK", "BLFH")
TOL = 2e-8
TAGS = np.array([-0.5, 0, 0.5, -0.25, 0.25])


def optical(r, h):
    return atanh(r * sqrt(h)) / sqrt(h) if h else r


def distance(x, y, h):
    if not h:
        return float(np.linalg.norm(x - y))
    a = (1 - h * (x @ y)) / sqrt((1 - h * (x @ x)) * (1 - h * (y @ y)))
    return acosh(max(1.0, a)) / sqrt(h)


def material():
    """The generating side only. Read the measured Gram in the P material registration."""

    def item(v):
        import sympy as sy

        return float(sy.sympify(v))

    gram = read("rail_pool")["arms"]["P"]["gram"]
    G = np.array([[item(t) for t in row] for row in gram])
    D = G.diagonal()[:, None] + G.diagonal() - 2 * G
    return frame(D, BASIS["P"])


def fixture(X, h):
    """Time zero of the chart labels the first mark at the centre, absent from the inputs."""
    f = packet()
    raw = np.array(
        [[float(f.diff((s, j)).eval(float(t))) for j in range(3)] for t in TAGS]
    )
    Y = dict(zip(LABELS, X, strict=True))
    path = [(Y[i] + Y[j]) / 2 for i, j in zip("JABCD", "ABCDL", strict=True)]
    clocks = {}
    for j, i in enumerate(SITES):
        u0, b = 3 * j - 7, 0.7 + (j * 7 % 11) / 5
        r = float(np.linalg.norm(Y[i]))
        c = 1 / r
        mu, d, q = raw.T
        cols = np.column_stack((-mu, d - c * mu, -q + 3 * c * d - (3 * c * c - h) * mu))
        gains = np.array([j + 2, -(j + 1), (-1) ** j * (j + 3)])

        def echo(x, t, u0=u0, b=b, r=r, i=i):
            m = u0 + b * (t + optical(r, h))
            dt = b * distance(Y[i], x, h)
            return [m - dt, m + dt]

        clocks[i] = {
            "marks": (u0 + b * (TAGS - TAGS[0])).tolist(),
            "channels": (cols * gains).tolist(),
            "echoes": {
                k: echo(Y[k], -optical(float(np.linalg.norm(Y[k])), h))
                for k in SITES
                if k != i
            },
            "moving": [echo(x, 8 + 3 * n) for n, x in enumerate(path)],
        }
    return clocks, np.array(path)


class SameRadius(ValueError):
    """The two stations cannot fix a ratio by the off-diagonal formula."""


def transfer(a, b):
    A = np.asarray(a["channels"])
    B = np.asarray(b["channels"])
    T = np.linalg.solve(A[:3], B[:3])
    if np.max(abs(np.tril(T, -1))) > 1e-9 or np.max(abs(A[3:] @ T - B[3:])) > 1e-9:
        raise ValueError("inconsistent degree readings")
    if abs(T[0, 2]) < 1e-10:
        if max(abs(T[0, 1]), abs(T[1, 2])) > 1e-9:
            raise ValueError("inconsistent off diagonal entries")
        raise SameRadius("choose distinct calibration radii")
    return 1 - T[0, 1] * T[1, 2] / (T[1, 1] * T[0, 2])


def split(record, echo):
    a, _, b, *_ = record["marks"]
    start, stop = echo
    if b <= a or stop < start:
        raise ValueError("reversed interval")
    return ((start + stop) / 2 - a) / (b - a), (stop - start) / (2 * (b - a))


def radial(k, l, short, long):
    """Only two ratios of radii and the first observer's differences of radar midpoints."""
    if not (1 < k < l and 0 < short < long):
        raise ValueError("need three increasing radii")
    q = long / short

    def integral(v, z):
        return optical(v, z) - optical(1, z)

    lower = (l - 1) / (k - 1)
    if q < lower - 1e-10:
        raise ValueError("below the flat ratio")
    if abs(q - lower) < 1e-10:
        z = 0.0
    else:
        low, high = 0.0, 1 / l**2
        for _ in range(52):
            z = (low + high) / 2
            if integral(l, z) / integral(k, z) < q:
                low = z
            else:
                high = z
    r = short / integral(k, z)
    return r, z / r**2


def survey(book, group):
    first, near, far = group[:3]
    a = book[first]
    k, l = [transfer(a, book[i]) for i in (near, far)]
    short, long = [-split(a, a["echoes"][i])[0] for i in (near, far)]
    r, h = radial(k, l, short, long)
    radii = {first: r, near: k * r, far: l * r}
    for j in SITES:
        if j in radii:
            continue
        try:
            radii[j] = r * transfer(a, book[j])
        except SameRadius:
            radii[j] = r * l * transfer(book[far], book[j])
            if abs(1 - radii[j] / r) > 1e-9:
                raise
    if any(v <= 0 or h * v * v >= 1 for v in radii.values()):
        raise ValueError("outside patch")
    G = np.full((3, len(SITES)), np.nan)
    for t, i in enumerate(group[:3]):
        v = radii[i]
        for j, w in radii.items():
            if i == j:
                G[t, SITES.index(j)] = v * v
            else:
                _, D = split(book[i], book[i]["echoes"][j])
                dot = (
                    (1 - sqrt((1 - h * v * v) * (1 - h * w * w)) * cosh(sqrt(h) * D))
                    / h
                    if h
                    else (v * v + w * w - D * D) / 2
                )
                G[t, SITES.index(j)] = dot
    A = G[:, [SITES.index(i) for i in group[:3]]]
    if np.max(abs(A - A.T)) > TOL:
        raise ValueError("asymmetric ranges")
    X = np.linalg.solve(np.linalg.cholesky(A), G).T
    if (
        max(abs(np.linalg.norm(x) - radii[i]) for x, i in zip(X, SITES, strict=True))
        > TOL
    ):
        raise ValueError("inconsistent radii")
    return h, X


def locate(X, dist, h):
    """Four anchors. The target supplies no clock or location."""
    B = np.column_stack((np.ones(4), X))
    if h:
        W = np.sqrt(1 - h * np.sum(X * X, axis=1)) * np.cosh(sqrt(h) * dist)
        z = np.linalg.solve(B, W)
        if z[0] <= 0:
            raise ValueError("wrong sheet")
        p = -z[1:] / (h * z[0])
        if abs(z[0] ** 2 * (1 - h * (p @ p)) - 1) > TOL:
            raise ValueError("failed norm test")
    else:
        z = np.linalg.solve(B, dist**2 - np.sum(X * X, axis=1))
        p = -z[1:] / 2
        if abs(z[0] - p @ p) > TOL:
            raise ValueError("failed norm test")
    return p


def track(X, h, book, group):
    anchors = X[[SITES.index(i) for i in group]]
    times = []
    path = []
    for n in range(len(book[group[0]]["moving"])):
        mid, dist = np.array([split(book[i], book[i]["moving"][n]) for i in group]).T
        t = mid - np.array([optical(float(np.linalg.norm(x)), h) for x in anchors])
        if np.ptp(t) > TOL:
            raise ValueError("different event times")
        p = locate(anchors, dist, h)
        if times and t[0] - times[-1] <= distance(p, path[-1], h):
            raise ValueError("no timelike connection")
        path.append(p)
        times.append(t[0])
    return np.array(times), np.array(path)


def validate(X, h, book, group, times, path):
    """Verify all ordered returns, including both directions between the remaining seven."""
    err = []
    a0 = np.array(book[group[0]]["marks"])
    normalized = (a0 - a0[0]) / (a0[2] - a0[0])
    for x, i in zip(X, SITES, strict=True):
        a = book[i]
        u = np.array(a["marks"])
        err.append(float(np.max(abs((u - u[0]) / (u[2] - u[0]) - normalized))))
        dt = optical(float(np.linalg.norm(x)), h)
        for y, j in zip(X, SITES, strict=True):
            if j == i:
                continue
            mid, D = split(a, a["echoes"][j])
            err.extend(
                [
                    abs(mid - dt + optical(float(np.linalg.norm(y)), h)),
                    abs(distance(x, y, h) - D),
                ]
            )
        for n, (t, p) in enumerate(zip(times, path, strict=True)):
            mid, D = split(a, a["moving"][n])
            err.extend([abs(mid - dt - t), abs(distance(x, p, h) - D)])
    if max(err) > TOL:
        raise ValueError("held-out return failed")
    return {
        "directed_station_returns": 90,
        "untouched_pairs": 21,
        "moving_returns": 50,
        "reserved_moving_returns": (len(SITES) - len(group)) * len(path),
        "all_match": True,
    }


def recover(book, group):
    h, X = survey(book, group)
    t, p = track(X, h, book, group)
    record = validate(X, h, book, group, t, p)
    speeds = np.linalg.norm(np.diff(p, axis=0), axis=1) / np.diff(t)
    proper = {}
    for x, i in zip(X, SITES, strict=True):
        a = book[i]["marks"]
        proper[i] = round(sqrt(1 - h * float(x @ x)) / (a[2] - a[0]), 9)
    return {
        "anchor_order": group,
        "curvature": round(h, 11),
        "proper_time_per_clock_unit": proper,
        "chart": np.round(X, 8).tolist(),
        "event_dates": np.round(t, 8).tolist(),
        "event_positions": np.round(p, 8).tolist(),
        "chord_speed": np.round(speeds, 8).tolist(),
        "validation": record,
    }, (h, X, t, p)


def make():
    M = material()
    result = {}
    for h0 in (0.0, 1 / 36):
        book, target = fixture(M, h0)
        teams = {}
        for group in GROUPS:
            row, (h, X, _t, p) = recover(book, group)
            assert abs(h0 - h) < 1e-10
            U = np.linalg.solve(
                X[[SITES.index(i) for i in group[:3]]],
                M[[LABELS.index(i) for i in group[:3]]],
            )
            assert np.max(abs(U @ U.T - np.eye(3))) < TOL
            assert (
                np.max(abs(X @ U - M[1:])) < TOL and np.max(abs(p @ U - target)) < TOL
            )
            teams[group] = row
        result["flat" if not h0 else "static_L6"] = {
            "supplied_records": book,
            "readers": teams,
        }
    return {
        "scope": "2b. Conditional numerical inverse on a material template. Optical signals, affine station clocks, event matches and light returns are supplied examples. No measured curvature, inertial motion or proper time claimed.",
        "sites": SITES,
        "material_source": read("rail_pool")["source"],
        "inputs": {"rail_pool.json": digest(HERE / "rail_pool.json")},
        "max_numeric_discrepancy_allowed": TOL,
        "examples": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2))

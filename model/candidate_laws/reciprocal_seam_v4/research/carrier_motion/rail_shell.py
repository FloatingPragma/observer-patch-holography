"""Matched material shells, deposited field work and an independent aperture test."""

import json
from fractions import Fraction as F
from itertools import combinations, product

import numpy as np

from . import rail_stress as source
from .registration import HERE, digest

fr = source.fr
NAMES = "ABCDHJKL"
MARKS = "ACHJ"
ANGLES = ["AB", "CB", "CD", "DE", "HE", "AJ", "KB", "DL"]
DARTS = [(7764, 7767), (7736, 7784), (7742, 7730), (7432, 7456)]
TAPS = [(7765, 7786), (7412, 7456)]
SIX = [
    (7767, 7765),
    (7737, 7414),
    (7743, 7742),
    (7786, 7789),
    (7432, 7764),
    (7733, 7741),
]


def dart(d):
    return tuple(1597170000 + t for t in d)


def coords(answers):
    """Material step chart. The alternate registrations differ only in normal signs."""
    T, G = source.bank()

    def decode(x):
        y = np.array(x) / source.GRID
        hits = np.flatnonzero(
            abs(T[5:8] - y[5:8, None]).max(axis=0) <= 0.51 / source.GRID
        )
        if len(hits) != 1 or max(abs(T[:, hits[0]] - y)) > 0.51 / source.GRID:
            raise ValueError("angular check")
        return G[hits[0]] / 2

    v = {e: decode(answers[e]) for e in ANGLES}

    def unit(a):
        return a / np.linalg.norm(a)

    x = unit(v["CD"] - v["CB"])
    y = unit(-v["CB"] - v["CD"])
    normal = unit(v["AJ"] - v["AJ"] @ x * x - v["AJ"] @ y * y)
    M = np.array([x, y, normal]).T
    np.testing.assert_allclose(M.T @ M, np.eye(3), atol=1e-12)
    # Recover the origin by using one further terminal report at A.
    points = {"A": -decode(answers["AG"]) @ M}
    for a, b, key, sign in [
        ("A", "B", "AB", 1),
        ("B", "C", "CB", -1),
        ("C", "D", "CD", 1),
        ("D", "E", "DE", 1),
        ("E", "H", "HE", -1),
    ]:
        points[b] = points[a] + sign * v[key] @ M
    charts = {}
    for name, sz in [("outward", [1, 1, 1]), ("classes", [1, -1, -1])]:
        for (a, b, key, sign), z in zip(
            [("A", "J", "AJ", 1), ("B", "K", "KB", -1), ("D", "L", "DL", 1)],
            sz,
            strict=True,
        ):
            d = sign * v[key] @ M
            d[2] = z * abs(d[2])
            points[b] = points[a] + d
        charts[name] = np.array([points[k] for k in NAMES])
    return charts


def measure(X, labels=NAMES):
    """All supporting faces, including a retained marker on a straight edge."""
    origin = X.mean(axis=0)
    faces = {}
    for i, j, k in combinations(range(len(X)), 3):
        n = np.cross(X[j] - X[i], X[k] - X[i])
        if np.linalg.norm(n) < 1e-9:
            continue
        n /= np.linalg.norm(n)
        if (origin - X[i]) @ n > 0:
            n = -n
        m = (X - X[i]) @ n
        if max(m) > 1e-8:
            continue
        ids = tuple(np.flatnonzero(abs(m) < 1e-8))
        if ids in faces:
            continue
        Y = X[list(ids)]
        center = Y.mean(axis=0)
        Y = Y - center
        u = Y[0] / np.linalg.norm(Y[0])
        order = np.argsort(np.arctan2(Y @ np.cross(n, u), Y @ u))
        Z = Y[order]
        area = np.cross(Z, np.roll(Z, -1, axis=0)).sum(axis=0) @ n / 2
        height = (center - origin) @ n
        assert area > 0 and height > 0
        faces[ids] = (area, area * height / 3)
    A, V = map(sum, zip(*faces.values(), strict=True))
    return (
        float(A),
        float(V),
        {
            "".join(labels[i] for i in ids): round(float(z[0]), 11)
            for ids, z in faces.items()
        },
    )


def summary(X, labels=NAMES):
    a, v, faces = measure(X, labels)
    return {
        "area": round(a, 11),
        "volume": round(v, 11),
        "area_over_volume_power": round(a / v ** (2 / 3), 11),
        "faces": faces,
    }


def reading(p, labels):
    return source.probe(p.rail, ["AG", *ANGLES], labels)


def launch(t, s):
    p, (E, _) = fr.launch(t, [(a, b, n * (s - t)) for a, b, n in source.CONTROL])
    p.rail = json.loads((HERE / "rail_signals.json").read_text())
    assert p.rail["guide"] == [p.faces["homes"][key] for key in source.ORDER]
    g = p.chart
    for key in TAPS:
        list(g.series(dart(key), 4))
    for key in DARTS:
        g.face(*dart(key))
    return p, (E, [F()] * len(g.area))


def evolve(p, start, active):
    g = p.chart
    labels = {
        p.faces["homes"][k]: v for k, v in zip(source.ORDER, fr.TYPES, strict=True)
    }
    initial = labels.copy()
    state = start
    exterior = []
    for i in range(2):
        E, z = fr.balance.step(g, state)
        if i == 0:
            total = sum(E[dart(key)] for key in SIX)
        if active:
            for link in p.pairs:
                fr.release(p, link, E, labels)
        fr.check_charges(E, labels)
        exterior.append([E[k] - state[0][k] for k in fr.outside.LINKS])
        state = E, z
    assert labels == initial
    return state, total, p.infer(exterior), reading(p, labels)


def energy(g, active, parked):
    a, b = active
    c, d = parked
    changed = [e for e in set(a) | set(c) if e[0] < e[1] and a.get(e, 0) != c.get(e, 0)]
    electric = sum(a[e] ** 2 - c[e] ** 2 for e in changed)
    face = sum(9 * u * (x * x - y * y) for x, y, u in zip(b, d, g.area, strict=True))
    cross = sum(
        -b[i] * sum(a[e] for e in bd) + d[i] * sum(c[e] for e in bd)
        for i, bd in enumerate(g.boundary)
    )
    assert len(changed) == 16 and sum(x != y for x, y in zip(b, d, strict=True)) == 3
    return (electric, face, cross)


def pilots(g, state, shear=0, centers=None):
    # Opposite signed integer circulations on switched copies. No further material step.
    out = []
    for k in range(len(DARTS)):
        values = []
        for sign in [-1, 1]:
            E, z = state
            E = E.copy()
            for j, n in enumerate(
                [-shear, shear, 8, 0] if k == 2 else [8 * int(i == k) for i in range(4)]
            ):
                if n:
                    for e in g.boundary[g.face(*dart(DARTS[j]))]:
                        fr.outside.add(E, e, n * sign)
            P, Q = map(dart, TAPS)
            first = fr.balance.step(g, (E, z))
            second = fr.balance.step(g, first)
            values.append([first[0][P], second[0][P], first[0][Q], second[0][Q]])
        if centers is not None:
            ctr = [str((x + y) / 2) for x, y in zip(*values, strict=True)]
            assert not centers or centers == ctr
            centers[:] = ctr
        out.append([(y - x) / 16 for x, y in zip(*values, strict=True)])
    return out


def array(a):
    return np.array(a, dtype=float)


def markers(X):
    return X[[NAMES.index(i) for i in MARKS]]


def flatten(a):
    return [list(map(str, row)) for row in a]


def make():
    p, base = launch(0, 0)
    labels = {
        p.faces["homes"][k]: v for k, v in zip(source.ORDER, fr.TYPES, strict=True)
    }
    raw = reading(p, labels)
    charts = coords(raw)
    refs = pilots(p.chart, base)
    X = markers(charts["outward"])
    A = array(refs)[:, :3]
    hold = np.linalg.solve(np.column_stack([A, np.ones(4)]), array(refs)[:, 3])
    inverse = np.linalg.solve(A[1:] - A[0], X[1:] - X[0])

    def fit(G):
        Y = array(G)
        np.testing.assert_allclose(
            np.column_stack([Y[:, :3], np.ones(4)]) @ hold, Y[:, 3], atol=1e-12, rtol=0
        )
        return (Y[:, :3] - A[0]) @ inverse + X[0]

    cases = []
    for t, s in product([-1, 0, 1], repeat=2):
        p, state = launch(t, s)
        active, S, jobs, stopped = evolve(p, state, True)
        parked, T, blank, dark = evolve(p, state, False)
        assert S == T == 11 + 9 * t
        assert jobs == (4, -4, t, 0) and blank[:2] == (0, 0)
        contribution = energy(p.chart, active, parked)
        W = sum(contribution, F()) / 108
        assert W == (S - 11) / 243 == F(t, 27)
        assert raw == reading(p, labels) == stopped == dark
        measures = {}
        midpoints = {}
        for key, e, bank in [
            ("start", state, raw),
            ("active", active, stopped),
            ("parked", parked, dark),
        ]:
            midpoints[key] = []
            f = pilots(p.chart, e, centers=midpoints[key])
            assert f == refs
            data = {a: summary(v) for a, v in coords(bank).items()}
            data["field"] = summary(fit(f), MARKS)
            measures[key] = {a: [r["area"], r["volume"]] for a, r in data.items()}
        assert measures["start"] == measures["active"] == measures["parked"]
        cases.append(
            {
                "t": t,
                "s": s,
                "six_sum": str(S),
                "work": str(W),
                "electric_magnetic_mixed_over_chi": list(map(str, contribution)),
                "measurement": measures,
                "pilot_centers": midpoints,
            }
        )
    controls = {}
    for shear in [-1, 1]:
        shifted = pilots(p.chart, active, shear)
        Y = fit(shifted)
        np.testing.assert_allclose(Y[2], X[2] + shear * (X[1] - X[0]) / 8, atol=1e-12)
        controls[str(shear)] = {
            "response": flatten(shifted),
            "measured": summary(Y, MARKS),
        }
    a = summary(X, MARKS)
    assert (
        controls["-1"]["measured"]["area"]
        < a["area"]
        < controls["1"]["measured"]["area"]
    )
    radius = np.sqrt(3) * 1e-6 * np.linalg.norm(inverse, 2) / 8
    diameter = (
        max(np.linalg.norm(i - j) for i, j in combinations(X, 2))
        + np.linalg.norm(X[1] - X[0]) / 8
    )
    return {
        "source": {k: p.rail[k] for k in ["run", "seed", "release", "manifest_sha256"]},
        "inputs": {
            f.name: digest(f)
            for f in [HERE / "rail_signals.json", HERE / "rail_stress.json", fr.OUT]
        },
        "scope": "2a to conditional 2b. Calibrated occupied hull, independent signed field replies on four spectators. No proper area assumption.",
        "order": NAMES,
        "homes": {k: p.faces["homes"][k] for k in NAMES},
        "charts": {
            name: {
                "positions": v.round(12).tolist(),
                "center": v.mean(axis=0).round(12).tolist(),
                **summary(v),
            }
            for name, v in charts.items()
        },
        "marker_order": MARKS,
        "spectator": a,
        "matched_trits": raw,
        "probe": {
            "darts": [list(k) for k in DARTS],
            "taps": [list(k) for k in TAPS],
            "radius_limit": round(float(radius) + 1e-10, 10),
            "area_error_limit": round(
                float(8 * radius * (diameter + radius)) + 1e-9, 9
            ),
            "volume_error_limit": round(
                float(((diameter + 2 * radius) ** 3 - diameter**3) / 6) + 1e-9, 9
            ),
            "common_response": flatten(refs),
            "affine_determinant": round(float(np.linalg.det(A[1:] - A[0])), 15),
            "aperture_controls": controls,
        },
        "cases": cases,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, allow_nan=False))

"""Material calibration, face fronts and the later of two matched pulse arrivals."""

import json
from fractions import Fraction as F
from itertools import combinations

import numpy as np

from . import compass_map as compass
from . import sky_orient as orient
from . import sky_signal as sky
from .registration import HERE, digest

TAPES = HERE / "sky_bearing_tapes.json"
ANCHORS = ((0, 0, 1), (0, 2, 1), (-1, 1, 1), (-1, 0, 2))


def calibration(window, ref, station):
    """Only unit transfers, mutual electric returns, and the stock Gram."""
    a = window["root"]
    table = window["pilots"]
    rows = {(x, y): np.array(z) for x, y, z, t in table}
    rows.update({(y, x): -v for (x, y), v in rows.copy().items()})
    h = {(x, y): np.array(t) for x, y, z, t in table}
    h.update({(y, x): -v for (x, y), v in h.copy().items()})

    def star(v):
        return sorted(y for x, y in rows if x == v)

    contacts = star(a)
    assert list(map(int, station["peers"])) == contacts
    pilots = ref[station["slots"]]
    incident = [rows[a, y] for y in contacts]
    assert all(np.array_equal(incident @ v, h[key]) for key, v in rows.items())
    match = {}
    for j, x in enumerate(contacts):
        q = np.stack([h[x, w] for w in star(x)], axis=1)
        index, perm = compass.join(q)
        assert index == j and star(x)[perm[j]] == a
        match[x] = [star(x)[k] for k in perm]
    # The face opposite arm i meets the other two and misses i.
    local = np.abs(incident)
    assert local.shape == (3, 10)
    roots = [
        int(np.flatnonzero((local.sum(axis=0) == 2) & (row == 0)).item())
        for row in local
    ]
    C = np.array([z for x, y, z, t in table])
    K = C.T @ C
    assert set(np.unique(K)) == {-1, 0, 6}
    adj = [set(np.flatnonzero(row < 0).tolist()) for row in K]
    # Unfold triangular cells by reflections. Test every adjacency.
    coords = {v: -np.eye(3, dtype=int)[j] for j, v in enumerate(roots)}
    for _ in range(10):
        for i, j in combinations(list(coords), 2):
            if j not in adj[i]:
                continue
            shared = adj[i] & adj[j]
            if len(shared) != 2:
                continue
            for k in shared & coords.keys():
                (r,) = shared - {k}
                xy = coords[i] + coords[j] - coords[k]
                if r in coords:
                    assert np.array_equal(coords[r], xy)
                coords[r] = xy
    X = np.array([coords[i] for i in range(10)])
    assert (X.sum(axis=1) == -1).all()
    for i, j in combinations(range(10), 2):
        assert (j in adj[i]) == bool(np.sum((X[i] - X[j]) ** 2) == 2)
    locations = X @ pilots + pilots.sum(axis=0) / 2
    return contacts, match, rows, roots, K, X, locations, pilots


def readings(w, mode):
    t = w["trials"][mode]
    # Faces compare the signed sums of the six pre-update electric records.
    turns = np.array([[F(v) for v in row] for row in t["turns"]], object)
    faces = -turns.cumsum(axis=0) / 3
    arms = {
        int(a): np.array([[F(x) for x in row] for row in seq], object)
        for a, seq in t["outward"].items()
    }
    return faces, arms


def flux(rows, loc, B, arms, owner, step):
    """Outgoing electric seam and signed magnetic sums on its two sides."""
    edges = {}
    total = np.zeros(3)
    for j, peer in enumerate(sorted(b for a, b in rows if a == owner)):
        c = rows[owner, peer]
        f, g = (int(np.flatnonzero(c == s).item()) for s in (1, -1))
        start = arms[owner][step - 2, j]
        end = arms[owner][step - 1, j]
        p, q = B[step - 1, f], B[step - 1, g]
        assert end - start == (p - q) / 3
        power = (start + end) * (p + q) / 12
        if power:
            edges[f"{f}>{g}" if power > 0 else f"{g}>{f}"] = str(abs(power))
        total += float(power) * (loc[g] - loc[f])
    return edges, total


def first(seq):
    return next((t for t, v in enumerate(seq, 1) if v), None)


def pairs(X, pos, B):
    # Form sorted equal-axial pairs before looking at the arrival times.
    y = X[:, 1] - X[:, 2]
    data = {}
    for i, j in combinations(range(10), 2):
        if X[i, 0] != X[j, 0]:
            continue
        left, right = sorted((i, j), key=lambda a: y[a])
        p = int(X[i, 0])
        m, z = int(y[i] + y[j]) // 2, abs(int(y[i] - y[j])) // 2
        assert (p, m, z) not in data and z > 0
        data[p, m, z] = (left, right)
    for u, v in combinations(data, 2):
        i, j = data[u]
        k, l = data[v]

        def d(a, b):
            return float(np.sum((pos[a] - pos[b]) ** 2))

        d1 = (d(i, k) + d(j, l)) / 2
        d2 = (d(i, l) + d(j, k)) / 2
        assert (
            d1 < d2
            and abs(d1 - (1 + orient.G) / 2 * np.dot([3, 1, 1], (np.array(u) - v) ** 2))
            < 1e-11
        )

    def record(key):
        i, j = data[key]
        a, b = B[:, i], B[:, j]
        onset = first(a * b * (a + b))
        assert onset == max(first(a), first(b))
        return {
            "p_y_z": list(key),
            "faces": [i, j],
            "first": min(first(a), first(b)),
            "joint": onset,
            "sign": int(a[onset - 1] + b[onset - 1] > 0) * 2 - 1,
        }

    mat = np.array([[1, *k] for k in ANCHORS])
    fit = np.linalg.solve(mat, [record(k)["joint"] for k in ANCHORS])
    assert np.allclose(fit, [2.5, 0.5, 0.5, 0.5], rtol=0, atol=1e-12)
    out = []
    for point in sorted(data):
        p, m, z = point
        row = record(point)
        row.update(used=point in ANCHORS, prediction=round(np.dot(fit, [1, p, m, z])))
        assert row["joint"] - row["prediction"] == int(p < -1)
        assert row["joint"] - row["first"] == z
        out.append(row)
    return out


def extent(X, pos, B):
    """Two nonzero extents at the same centre, holding the axis fixed."""
    out = []
    mid = []
    for z in (1, 3):

        def find(y):
            return int(np.flatnonzero((X[:, 1] == 0) & (X[:, 0] - X[:, 2] == y)).item())

        l, r = find(-z), find(z)
        mid.append((pos[l] + pos[r]) / 2)
        assert (
            abs(
                float(np.linalg.norm(pos[l] - pos[r]))
                - 2 * z * np.sqrt((1 + orient.G) / 2)
            )
            < 1e-11
        )
        a, b = B[:, l], B[:, r]
        response = a * b * (a + b)
        n = first(response)
        assert n == (5 + z) // 2 and n == max(first(a), first(b))
        out.append(
            {
                "extent": z,
                "faces": [l, r],
                "early": first(a),
                "joint": n,
                "signed": str(response[n - 1]),
            }
        )
    assert orient.peak(mid[0] - mid[1]) < 1e-12
    return out


def analyze(w, ref, station):
    a, b = w["root"], w["next"]
    contacts, match, rows, roots, _K, X, loc, P = calibration(w, ref, station)
    B, arms = readings(w, "pulse")
    for mode, sign in (("reversal", -1), ("blank", 0)):
        Y, out = readings(w, mode)
        assert (Y == sign * B).all()
        for t in arms:
            assert (out[t] == sign * arms[t]).all()
    T = np.array([first(col) for col in B.T])
    mu = T[roots]
    H = P.mean(axis=0) / orient.C
    slope = np.linalg.solve(P, mu.mean() - mu)
    assert abs(slope @ H) < 1e-12
    predicted = mu.mean() + (loc - loc[roots].mean(axis=0)) @ slope
    assert np.max(abs(predicted - np.rint(predicted))) < 1e-10
    predicted = np.rint(predicted).astype(int)
    assert np.array_equal(T - predicted, (X[:, 0] < -1).astype(int))
    transfers = {}
    for endpoint in (a, b):
        e, v = flux(rows, loc, B, arms, endpoint, 2)
        assert list(e.values()) == ["1/2916"] * 2
        assert (
            np.linalg.norm(v / np.linalg.norm(v) - slope / np.linalg.norm(slope))
            < 1e-12
        )
        transfers[endpoint] = e

    active = {i: first(np.any(seq != 0, axis=1)) for i, seq in arms.items()}
    diffs = np.array([active[y] - active[a] for y in contacts])
    apparent = np.linalg.solve(P, diffs)
    assert np.linalg.norm(apparent - slope + H / (3 * orient.C)) < 1e-12
    for j, z in enumerate(match[b]):
        assert active[z] == active[b] - diffs[j]

    def mean(v):
        tags = np.any([rows[x, y] != 0 for x, y in rows if x == v], axis=0)
        assert tags.sum() == 3
        return F(int(T[tags].sum()), 3)

    other = np.array([float(mean(y) - mean(a)) for y in contacts])
    assert np.linalg.norm(np.linalg.solve(P, other) - slope) < 1e-12

    return {
        "launch": w["launch"],
        "root": a,
        "next": b,
        "contacts": contacts,
        "opposite_faces": roots,
        "matched_next": match[b],
        "positions": X.tolist(),
        "arrivals": T.tolist(),
        "front": predicted.tolist(),
        "first_signed": [str(col[t - 1]) for col, t in zip(B.T, T, strict=True)],
        "direction": (slope / np.linalg.norm(slope)).tolist(),
        "slowness": float(np.linalg.norm(slope)),
        "fluxes": transfers,
        "first_activity": active,
        "apparent_normal": float(apparent @ H),
        "pair_readings": pairs(X, loc, B),
        "same_centre": extent(X, loc, B),
    }


def make():
    t = json.loads(TAPES.read_bytes())
    pilots = json.loads(orient.TAPES.read_bytes())
    assert digest(sky.cf.MANIFEST) == t["manifest_sha256"] == pilots["manifest_sha256"]
    assert digest(sky.cf.SOURCE) == t["registration_sha256"]
    ref, _ = orient.axes(pilots)
    return {
        "manifest_sha256": t["manifest_sha256"],
        "tape_sha256": digest(TAPES),
        "stock_sha256": digest(orient.TAPES),
        "cases": [
            analyze(w, ref, pilots["receivers"][str(w["root"])]) for w in t["windows"]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=2, sort_keys=True))

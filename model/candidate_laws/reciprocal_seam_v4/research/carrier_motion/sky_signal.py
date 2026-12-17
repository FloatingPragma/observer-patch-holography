"""From twelve signed electric returns to the local filters of the Maxwell construction.

The registered ten-face experiment and an infinite regular continuation
give distinct predictions. The continuation is a mathematical comparison.
No physical sky coordinates are supplied to either inference.
"""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import comb, pi, sqrt

import numpy as np

from . import catalogue_field as cf
from .registration import HERE, digest

TAPES = HERE / "sky_signal_arms.json"
C0 = sqrt(3 / 2)
V0 = sqrt(3) / 2
NORM = sqrt(C0 / (18 * V0)) / C0**2
SIZES = (1, 2, 4, 8, 16, 32)

RAYS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def add(u, v):
    return u[0] + v[0], u[1] + v[1]


def sub(u, v):
    return u[0] - v[0], u[1] - v[1]


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + (a[0] * b[1] + a[1] * b[0]) / 2


def chart(c):
    faces = c["faces"]
    owner = {}
    for j, face in enumerate(faces):
        for t, e in enumerate(pairwise(face + [face[0]])):
            assert e not in owner
            owner[e] = j, t
    labels = {0: ((0, 0), 0)}
    queue = [0]
    by_edge = {}
    while queue:
        j = queue.pop()
        x, r = labels[j]
        face = faces[j]
        for t, e in enumerate(pairwise(face + [face[0]])):
            y = add(x, RAYS[(r + t) % 6])
            by_edge[e] = (x, y)
            if e[::-1] in owner:
                b, q = owner[e[::-1]]
                tag = y, (r + t + 3 - q) % 6
                if b not in labels:
                    labels[b] = tag
                    queue.append(b)
                assert labels[b] == tag
    assert len(labels) == len(faces) == 10

    def seam(e):
        k = tuple(e)
        return by_edge[k] if k in by_edge else by_edge[k[::-1]][::-1]

    a, b = seam(c["launch"]), seam(c["receiver"])
    adjacent = {e: (x, y) for e, (x, y) in by_edge.items() if e[0] in c["receiver"]}
    assert len(adjacent) == 6
    return a, b, adjacent


def temporal(row):
    """Filter the even mean inferred from the positive stops. The earlier baseline is zero."""
    e = [F(0)] + list(map(F, row))
    q = [e[0]] + [(x + y) / 2 for x, y in pairwise(e)]
    h = [9 * (2 * q[n] - q[abs(n - 1)] - q[n + 1]) for n in range(len(row))]
    return [
        sum(comb(2 * m, m + n) * h[abs(n)] for n in range(-m, m + 1)) / 4**m
        for m in range(len(h))
    ]


def exact(case, receipt):
    C, index = cf.incidence(case["faces"])
    k = np.asarray(C.T * C, dtype=int)
    B = 36 * np.eye(len(k), dtype=object) - k
    d = case["charge_thirds"]
    i, u = index(case["launch"])
    x = d * u * np.asarray(C[i, :], dtype=int).reshape(-1).astype(object)
    predictions = {}
    for name, rows in receipt.items():
        predictions[name] = {}
        for holder, ports in rows.items():
            for peer, p in ports.items():
                predictions[name][int(holder), int(peer)] = temporal(p)
    readings = predictions["original"]
    edge = tuple(case["receiver"])
    assert list(map(F, receipt["original"][str(edge[0])][str(edge[1])])) == list(
        map(F, case["replay_thirds"])
    )
    for m in range(12):
        for e, data in readings.items():
            j, v = index(e)
            y = v * np.array(C[j, :], int).reshape(-1)
            assert data[m] == F(int(y @ x), 36**m)
            assert predictions["opposite"][e][m] == -data[m]
            assert predictions["blank"][e][m] == 0
        assert readings[edge][m] == -readings[edge[::-1]][m]
        for owner in edge:
            assert sum(z[m] for e, z in readings.items() if e[0] == owner) == 0
        x = B @ x
    return {f"{i}/{j}": [str(t) for t in s] for (i, j), s in readings.items()}


def kernel(radius):
    """Heat multiplier on a periodic cell. Each image tail is at most 4 exp(-72)."""
    size = 64 * radius + 8
    freq = 2 * np.pi * np.arange(size) / size
    eig = (
        np.cos(freq[:, None])
        + np.cos(freq[None, :])
        + np.cos(freq[:, None] - freq[None, :])
        + 15
    ) / 18
    K = np.fft.ifft2(eig ** (24 * radius**2)).real
    return {(x, y): K[x, y] for x in range(-6, 7) for y in range(-6, 7)}


def initial_moments(a, b, d):
    """Exact regular continuation through degree eleven, with independent sign."""
    row = {a[0]: d, a[1]: -d}
    values = []
    for m in range(12):
        values.append(F(row.get(b[0], 0) - row.get(b[1], 0), 36**m))
        nxt = {}
        for x, q in row.items():
            nxt[x] = nxt.get(x, 0) + 30 * q
            for delta in RAYS:
                j = add(x, delta)
                nxt[j] = nxt.get(j, 0) + q
        row = nxt
    return values


def components(adj, owner, read):
    # Each observer uses only the two side ports. The central seam is excluded.
    side = [
        edge for edge in adj if edge[0] == owner and edge[1] not in {e[0] for e in adj}
    ]
    assert len(side) == 2
    axes = np.array([sub(*adj[e]) for e in side]) @ np.array([[1.0, 0], [0.5, V0]])
    return np.linalg.solve(axes, [read(adj[e]) for e in side])


def regular(case, heat):
    a, b, adj = chart(case)
    d = case["charge_thirds"]
    port = initial_moments(a, b, d)
    target = d * NORM * V0 / (8 * pi)
    direction = np.array(sub(*a)) @ np.array([[1.0, 0], [0.5, V0]])
    for axis in [a, b]:
        assert dot(sub(*axis), sub(*axis)) == 1
    by_width = []
    for r, H in heat.items():

        def read(g, H=H, r=r):
            delta = (
                H[sub(a[0], g[0])]
                - H[sub(a[0], g[1])]
                - H[sub(a[1], g[0])]
                + H[sub(a[1], g[1])]
            )
            return NORM * r**3.5 * d * delta

        z = [components(adj, p, read) for p in case["receiver"]]
        axis = np.array(sub(*b)) @ np.array([[1.0, 0], [0.5, V0]])
        assert max(abs(axis @ v - read(b)) for v in z) < 1e-11
        by_width.append(
            {
                "R": r,
                "central": float(read(b)),
                "sides": [p.tolist() for p in z],
                "frame_difference": float(np.linalg.norm(z[0] - z[1])),
                "scaled_error": max(
                    float(np.linalg.norm(v * sqrt(r) - target * direction)) for v in z
                ),
                "electric_norm_per_sqrt_solid_angle": float(
                    np.linalg.norm(z[0]) / (4 * pi**1.5)
                ),
            }
        )
    return {
        "source_faces": a,
        "receiver_faces": b,
        "orientation": dot(sub(*a), sub(*b)),
        "early_central": list(map(str, port)),
        "scaled_limit": (target * direction).tolist(),
        "widths": by_width,
    }


def make():
    cases = json.loads(cf.SOURCE.read_bytes())
    tape = json.loads(TAPES.read_bytes())
    assert digest(cf.MANIFEST) == cases["manifest_sha256"] == tape["manifest_sha256"]
    assert digest(cf.SOURCE) == tape["registration_sha256"]
    heat = {r: kernel(r) for r in SIZES}
    report = []
    for c, t in zip(cases["cases"], tape["cases"], strict=True):
        closed = exact(c, t)
        regular_case = regular(c, heat)
        key = "/".join(map(str, c["receiver"]))
        assert closed[key][:2] == regular_case["early_central"][:2]
        report.append(
            {
                **{k: c[k] for k in ("label", "launch", "receiver", "charge_thirds")},
                "fixed_boundary": closed,
                "regular_continuation": regular_case,
            }
        )
    return {
        **{
            k: tape[k]
            for k in (
                "release",
                "run",
                "seed",
                "shot",
                "manifest_sha256",
                "registration_sha256",
            )
        },
        "tapes_sha256": digest(TAPES),
        "scope": "Registered fixed exteriors. The fully enrolled planar extension is a separate limit.",
        "results": report,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))

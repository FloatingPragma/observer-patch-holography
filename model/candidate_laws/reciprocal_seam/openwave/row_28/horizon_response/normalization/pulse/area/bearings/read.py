"""Infer a shell and angular Gram table from twenty-four return comparisons."""

import json
from itertools import combinations
from math import atan2, pi, sqrt
from pathlib import Path

import numpy as np

from .. import read as area
from ...turn import read as turn

HERE = Path(__file__).resolve().parent
X = np.array([1.0, 0.0, 0.0])
OUT = 10**12


def clean(a):
    return (np.rint(np.asarray(a) * OUT) / OUT).tolist()


def matrix(n):
    return sum(x * p for x, p in zip(n, turn.ball.PAULI, strict=True))


def circuit(s, n):
    start = turn.pulse.step.rec.START
    g = start @ (sqrt(2) * start.conj().T)
    turn.near(g, turn.HOME)
    # The identical first stop to n=±1 of the half-exchange reference.
    axes = np.linalg.eigh(s * turn.X)[1][:, ::-1]
    radial = turn.follow(g, axes, pi / 2)
    target = (turn.UNIT + 3 * matrix(n) / 5) / 2
    mid = turn.leg(radial, target)
    end = turn.leg(mid, turn.UNIT / 2)
    table = turn.joint(end)
    turn.near(table.T @ table, np.eye(3))
    turn.near(np.linalg.det(table), 1.0)
    # Independent algebra from the polar factor.
    w = s * np.cross(X, n)
    v = (9 - s * float(X @ n)) * turn.UNIT + 1j * matrix(w)
    turn.near(end * sqrt(2 / turn.weight(end)), v / np.sqrt(np.linalg.det(v)))
    return table, turn.weight(end)


def tangent(table):
    skew = table - table.T
    den = 1 + np.trace(table)
    assert den > 0
    return np.array([skew[2, 1], skew[0, 2], skew[1, 0]]) / den


def reconstruct(tables, error=0.0):
    # Each pair is decoded independently. No port, sign axis or radius input.
    assert 0 <= error <= 1e-5
    frames = []
    normals = []
    depths = []
    for plus, minus in tables:
        v, w = map(tangent, (plus, minus))
        r, ell = np.linalg.norm(v), np.linalg.norm(w)
        assert min(r, ell) > 0
        assert np.linalg.norm(v / r + w / ell) < 1e-11 + 88 * error
        normals.append(v / r)
        d, L = (1 / ell - 1 / r) / 2, (1 / ell + 1 / r) / 2
        h = sqrt(1 + d * d)
        b = 3 * h / L
        assert 0 < b < 1
        depths.append(2 * b / (1 + b * b))
        frames.append(np.r_[d, -v / r] / h)
    assert np.linalg.svd(normals, compute_uv=False)[-1] < 1e-10 + 154 * error
    frames = np.array(frames)
    return np.array(depths), frames @ frames.T


def triples(gram):
    edges = set()
    triangles = []
    for i in range(12):
        for j in range(i + 1, 12):
            if gram[i, j] > 0:
                edges.add((i, j))
    for i, j, k in combinations(range(12), 3):
        if {(i, j), (j, k), (i, k)} <= edges:
            f = [i, j, k]
            g = gram[np.ix_(f, f)]
            den = 1 + g[0, 1] + g[1, 2] + g[2, 0]
            triangles.append((f, 2 * atan2(sqrt(float(np.linalg.det(g))), den)))
    return triangles


def result():
    parent = turn.HERE / "record.json"
    master = json.loads(parent.read_bytes())
    calibration = area.HERE / "record.json"
    labels = json.loads(calibration.read_bytes())
    assert (
        master["manifests"] == labels["manifests"]
        and master["sites"] == labels["sites"]
    )
    assert master["input_sha256"] == labels["pulse_sha256"]
    assert master["runs"][-1]["edge"] == "half exchange"
    assert abs(master["runs"][-1]["h"] - pi / 2) < 1e-12
    assert labels["port_sha256"] == area.digest(area.ports.HERE / "record.json")
    # The recorded port comparison defines the settings for the second stop.
    rays = np.array([area.ports.trial(i)[0] for i in range(12)])
    runs = [[circuit(s, n) for s in (1, -1)] for n in rays]
    tables = np.array([[a for a, _ in row] for row in runs])
    kept = np.array([[b for _, b in row] for row in runs])
    y, G = reconstruct(tables)
    turn.near(y, np.full(12, 0.6))
    turn.near(G, rays @ rays.T)
    turn.near(np.linalg.eigvalsh(G), [0.0] * 9 + [4.0] * 3)
    faces = triples(G)
    assert [f for f, omega in faces] == labels["faces"]
    turn.near([omega for f, omega in faces], np.full(20, pi / 5))
    normals = np.array([tangent(a) for a in tables[:, 0]])
    assert np.linalg.matrix_rank(normals, tol=1e-10) == 2
    # Coarse margins for the error budgets in the note.
    for a in tables.reshape(-1, 3, 3):
        assert 1 + np.trace(a) > 3.9 and 0.05 < np.linalg.norm(tangent(a)) < 0.13
    assert 0.065 < np.min(kept)
    # Preserve the first turn at port 1 while changing both bearing and radius.
    v, w = map(tangent, tables[1])
    k = 3 * np.linalg.norm(v)
    other_radius = 2 * k / (1 + k * k)
    assert k < 1 and abs(other_radius - y[1]) > 0.03
    assert np.linalg.norm(w + v) > 0.01
    # Turn just the second stop of one pair around the master axis.
    moved = tables.copy()
    z = np.array([[1, 0, 0], [0, 0, -1], [0, 1, 0]])
    moved[1] = z @ tables[1] @ z.T
    tt, gg = reconstruct(moved)
    turn.near(tt, y)
    turn.near(np.trace(moved, axis1=2, axis2=3), np.trace(tables, axis1=2, axis2=3))
    i = int(np.argmax(np.abs(G[1] - gg[1])))
    assert abs(gg[1, i] - G[1, i]) > 0.5
    return dict(
        release=master["release"],
        manifests=master["manifests"],
        sites=master["sites"],
        turn_sha256=area.digest(parent),
        label_sha256=area.digest(calibration),
        signs=clean(tables),
        kept=clean(kept),
        radius_over_horizon=clean(y),
        gram=clean(G),
        faces=[f for f, _ in faces],
        solid_angles=clean([w for f, w in faces]),
        proper_fraction="9/500",
        first_only=dict(
            port=1,
            other_radius=clean(other_radius),
            other_minus=clean(-v),
            measured_minus=clean(w),
        ),
        twist=dict(pair=[1, i], dot=clean(G[1, i]), after=clean(gg[1, i])),
    )


if __name__ == "__main__":
    print(json.dumps(result(), indent=2))

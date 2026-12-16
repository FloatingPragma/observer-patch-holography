"""Five realizable coordinate settings. No optical kernel or clock used to select them."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from . import screen_area, screen_counts, screen_inputs, screen_patch, turned_screen
from ..row_27 import mark_fields

OUT = Path(__file__).with_suffix(".json")
FLIPS = np.array(list(product((1, -1), repeat=3)))
SHAPE = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 1, 0],
        [1, 0, 1],
        [0, 1, 1],
        [0, -1, -1],
    ]
)
G = np.diag(screen_area.AXES)


def orientations():
    # Integer matrices act on X/sqrt(3),Y,Z. Divide results by 2.
    yield 2 * np.eye(3, dtype=int)
    for i in [1, 2]:
        for sign in [1, -1]:
            r = 2 * np.eye(3, dtype=int)
            r[0, 0] = r[i, i] = 1
            r[0, i] = sign
            r[i, 0] = -3 * sign
            yield r


def panels(data):
    ports, areas = mark_fields.chart()
    ranks = mark_fields.ranks(ports, areas)
    good = {
        i
        for i, t in ranks.items()
        if t == 2 and all(areas[k] > 0 for row in ports[i] for k in row)
    }
    choose = np.array([i in good and j in good for i, j in data["pairs"]])
    coords = screen_area.lattice(data)[0][choose]
    ids = np.array(data["ids"])[choose]
    book = {tuple(x): int(i) for x, i in zip(coords, ids, strict=True)}
    assert len(book) == len(ids)
    # Encode triples for the membership search only. No carry is possible.
    key = np.array([1000000, 1000, 1])
    base = coords @ key
    masks = []
    for r in orientations():
        assert np.array_equal(r.T @ G @ r, 4 * G)
        offsets = SHAPE @ r.T
        assert abs(coords).max() + abs(offsets).max() < 500
        masks.append(
            np.stack(
                [
                    np.isin(base[:, None] + (offsets * sign) @ key, base)
                    for sign in FLIPS
                ]
            )
        )
    ok = np.logical_and.accumulate(np.array(masks), axis=3)
    available = ok.any(axis=1).all(axis=0)
    (index,) = np.flatnonzero(available[:, -1])
    origin = coords[index]
    matrices = []
    readings = []
    for i, r in enumerate(orientations()):
        choice = int(ok[i, :, index, -1].argmax())
        mat = FLIPS[choice, :, None] * r
        matrices.append(mat)
        readings.append([book[tuple(origin + x)] for x in SHAPE @ mat.T])
    return np.array(matrices), np.array(readings), available.sum(axis=0).tolist()


def squares(data, readings):
    ix = np.searchsorted(data["ids"], readings)
    assert np.array_equal(np.array(data["ids"])[ix], readings)
    p = screen_counts.terminal_counts(data)[ix]
    d = p[:, :, None] - p[:, None]
    # Divide count squares by two, average over terminal order.
    observed = (d * d).sum(axis=(3, 4))
    edges = SHAPE[:, None] - SHAPE[None]
    wanted = (edges * edges) @ screen_area.AXES
    assert np.all(observed == 4 * wanted)
    return p, wanted


def calibrate():
    # Transform oriented triangle areas in the scaled coordinate frame.
    # Sum outer products for the two projections in each setting.
    pairs = []
    rows = []
    for m in orientations():
        a, b, c = sp.Matrix(m).tolist()
        normals = []
        for sign in [1, -1]:
            n = sp.Matrix(a).cross(sp.Matrix(b) + sign * sp.Matrix(c)) / 4
            block = 3 * n * n.T
            normals.append(block)
            rows.append(
                [
                    block[i, j]
                    for i, j in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
                ]
            )
        pairs.append((normals[0] + normals[1]) / 2)
    # In the scaled basis |x cross y|² uses cof(G)=diag(1,3,3).
    target = sp.diag(1, 3, 3)
    a, b, c, d, e, k = sp.symbols("a b c d e k")
    w = [a, b, c, d, e]
    eq = sum((x * y for x, y in zip(w, pairs, strict=True)), sp.zeros(3)) - k * target
    (solution,) = sp.solve([*eq, sum(w) - 1], w + [k], dict=True)
    return [str(solution[x]) for x in w], str(solution[k]), sp.Matrix(rows).rank()


def closed(d):
    o, x, y, z, p, q, r, h = range(8)

    def L(i, j, k):
        return d[o, i] + d[o, j] - d[o, k] - d[i, j] + d[i, k] + d[j, k]

    check = 3 * (d[o, y] + d[o, z] + d[o, h]) - d[y, z] - d[y, h] - d[z, h]
    return np.array([L(x, y, p), L(x, z, q), L(y, z, r), check])


def forecast(p, t, weights):
    # Synthetic local normal-coordinate benchmark. No on-law curvature input.
    # A constant planar curvature is applied equally to every terminal setting.
    planar = (
        np.stack([np.sqrt(3) * p[:, :, :, 2], p[:, :, :, 0] - p[:, :, :, 1]], axis=-1)
        / 2
    )
    x = planar - planar[:, :1]
    chord = turned_screen.chord
    d = np.zeros((8, 8))
    for weight, poses in zip(weights, x, strict=True):
        for i in range(8):
            for j in range(i):
                d[j, i] = d[i, j] = (
                    d[i, j]
                    + weight
                    * sum(
                        chord(a, b, t) for a, b in zip(poses[i], poses[j], strict=True)
                    )
                    / 2
                )
    return closed(d)


def report():
    data = screen_inputs.read()
    matrices, readings, counts = panels(data)
    p, d = squares(data, readings)
    assert not closed(d).any()
    w, k, rank = calibrate()
    weight = [float(sp.Rational(u)) for u in w]
    t = 0.0005
    slope = (forecast(p, t, weight) - forecast(p, -t, weight)) / (2 * t)
    return dict(
        manifest=data["manifest_sha256"],
        input_sha256=screen_inputs.EXTRACT,
        registration=screen_patch.PIN,
        eligible_origins_4_7_8=[counts[i] for i in [3, 6, 7]],
        centre=int(readings[0, 0]),
        marks=data["pairs"][data["ids"].index(int(readings[0, 0]))],
        twice_rotation=matrices.tolist(),
        reports=readings.tolist(),
        placements=int(len(np.unique(readings))),
        stations=int(len(np.unique(p.reshape(-1, 3), axis=0))),
        weights=w,
        isotropic_coefficient=k,
        rank=rank,
        blank_squared=d.tolist(),
        synthetic_step=t,
        synthetic_slopes=slope.tolist(),
        scope="Registered electric positions. Common marks across distinct settings, common metric and driven surface curvature are assumptions.",
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")

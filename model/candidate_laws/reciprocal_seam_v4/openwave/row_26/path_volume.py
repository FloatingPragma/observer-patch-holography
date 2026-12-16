"""Can five monitored positions depend only on the launch stress profile?"""

from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import layer_aperture as la, probe_guide as guide

lc = la.lc
n = lc.n
OUT = Path(__file__).with_suffix(".json")
STOPS = (57, 60, 63, 66, 69)


def coordinates(sheet):
    """Three signed port directions, in units of the adjacent arm."""
    _, edges = sheet
    moves = {
        port: sign * axis
        for sign, triad in zip((1, -1), guide.guide.AXES, strict=True)
        for port, axis in zip(triad, np.eye(3, dtype=int), strict=True)
    }
    xyz = [np.zeros(3, dtype=int)]
    for i in range(1, 6):
        xyz.append(xyz[-1] + moves[edges[i, i + 1][-1]])
    xyz.append(xyz[2] + moves[edges[3, 0][-1]])
    return np.stack(xyz)


def volumes(xyz, paths):
    """Signed tetrahedron cofactors, with no metric or Qhull tolerance."""
    points = xyz[paths]
    cof = []
    for i in range(5):
        tet = np.delete(points, i, axis=1)
        a, b, c = (tet[:, 1:] - tet[:, :1]).transpose(1, 0, 2)
        cof.append((-1) ** i * (np.cross(a, b) * c).sum(axis=1))
    cof = np.stack(cof, axis=1)
    assert not cof.sum(axis=1).any()
    spatial = np.maximum(cof, 0).sum(axis=1)
    spacetime = abs(cof @ np.arange(5))
    return spatial, spacetime


def schedule(sheet):
    sector, calendar, injection, labels = guide.open_guide(sheet, [3], [1])
    assert n.WORDS == guide.WORDS
    seats = np.stack([np.flatnonzero(x) for x in (labels == 1).T])
    u = np.eye(len(labels), dtype=complex)
    # Count only paths reachable by stays or swaps, independently of phases.
    can = np.eye(len(labels), dtype=bool)
    for gate in guide.gates(sector):
        u = guide.advance(gate, u)
        for swap, *_ in gate[1]:
            can |= can[swap]
    assert not u[~can].any()
    blocks = np.ix_(seats.ravel(), seats.ravel())
    move = can[blocks].reshape(7, 20, 7, 20).any(axis=(1, 3)).T
    return calendar, injection, seats, u, move


def readout(sheet):
    """Sum the effects on the 20 neutral preparations, keeping every history."""
    calendar, start, seats, u, move = schedule(sheet)
    paths = np.array(list(product(range(7), repeat=5)))
    space, time = volumes(coordinates(sheet), paths)
    ok = move[paths[:, :-1], paths[:, 1:]].all(axis=1)
    paths = paths[ok]
    tables = np.zeros((space[ok].max() + 1, time[ok].max() + 1, 20, 20), complex)
    block = u[seats[None, :, :, None], seats[:, None, None, :]]
    first = np.linalg.matrix_power(u, STOPS[0] // len(calendar)) @ start
    assert np.array_equal(np.diff(STOPS), [len(calendar)] * 4)
    # A sharp visitor position keeps all twenty remaining words coherent.
    x = first[seats[paths[:, 0]]]
    for old, new in zip(paths.T[:-1], paths.T[1:], strict=True):
        x = block[old, new] @ x
    effects = x.conj().transpose(0, 2, 1) @ x
    np.add.at(tables, (space[ok], time[ok]), effects)
    np.testing.assert_allclose(tables.sum(axis=(0, 1)), n.ID, rtol=0, atol=2e-12)
    return tables, calendar, len(paths)


def changes():
    d = 2 * (lc.prepare(1) - lc.prepare(-1))
    z = (la.mc.cross(8, 9) - la.mc.cross(3, 6)) / 2
    u = n.ID[::-1]
    return dict(D0=d, D2=n.F @ d @ n.F.conj().T, Z2=n.F @ z @ n.F.conj().T, U=u)


def matched(parts):
    w = parts["D2"] + parts["Z2"] - parts["D0"] + parts["U"]
    assert np.array_equal(w, w.conj().T) and not w.diagonal().any()
    assert not any(np.vdot(e, w) for e in n.basis([0, 1, 4, 5]))
    assert not any(np.any(a) for a in lc.read(w, 0).values())
    pair = [n.ID / 20 + sign * w / 160 for sign in (1, -1)]
    assert all(np.linalg.eigvalsh(r).min() > 0 for r in pair)
    return pair


def record(tables, change):
    return np.einsum("abij,ji->ab", tables, change).real


def short_sign(parts):
    """Two sharp 34 signs, release and three continuing writes later."""
    u = parts["U"]
    assert np.array_equal(u @ u, n.ID)
    for gate in n.T:
        assert np.array_equal(u @ gate, gate @ u)
    assert all(not any(np.any(v) for v in lc.read(u, t).values()) for t in (0, 1))
    gates = n.B @ n.A @ n.B
    signs = (n.ID - n.P[2], n.P[2])
    effects = np.stack([a @ n.pull(gates, b) @ a for a in signs for b in signs])
    assert np.array_equal(32 * np.trace(effects, axis1=1, axis2=2), [327, 121, 121, 71])
    for key, x in parts.items():
        slope = np.einsum("kij,ji->k", effects, x)
        expected = np.array([3, -3, -3, 3]) if key == "U" else np.zeros(4)
        assert np.array_equal(16 * slope, expected)
    return effects[0] + effects[3]


def scores(p):
    i, j = np.indices(p.shape)
    c = 1 / sqrt(5)
    scale = (1 + c) * sqrt(1 - 2 * c)
    return [
        float(p[i > 0].sum()),
        float((p * i).sum() * scale / 6),
        float(p[j > 0].sum()),
        float((p * j).sum() * scale / 8),
    ]


def report():
    sheet = guide.registration()["1235"]
    tables, calendar, possible = readout(sheet)
    parts = changes()
    plus, minus = matched(parts)
    p, m = [record(tables, x) for x in (plus, minus)]
    assert np.all(p >= 0) and np.all(m >= 0)
    out = {key: scores(record(tables, x)) for key, x in parts.items()}
    for key, sign in [("ash", 1), ("oak", -1)]:
        u, v = lc.stress.CODE.T
        a = u + sign * 1j * v
        out[key] = scores(record(tables, np.outer(a, a.conj()) / 2))
    out.update(plus=scores(p), minus=scores(m))
    nonzero = p > 0
    nonzero[0, 0] = False
    loss = (m - p)[nonzero]
    assert loss.size == 9 and loss.min() > 7.16e-6
    same = short_sign(parts)
    neutral = []
    for t in (-1, 0, 1):
        arm = (n.ID + t * parts["U"]) / 20
        prob = float(np.vdot(same, arm).real)
        neutral.append(dict(t=t, agree=prob, readings=scores(record(tables, arm))))

    return dict(
        manifest=json.loads(guide.guide.OUT.read_text())["manifest"],
        holders=sheet[0],
        visitor=sheet[1][3, 0][0],
        coordinates=coordinates(sheet).tolist(),
        appointments=calendar,
        stops=STOPS,
        reachable=possible,
        plus=p.tolist(),
        minus=m.tolist(),
        smallest_loss=float(loss.min()),
        complement=neutral,
        columns=["spatial_nonzero", "mean_hull", "spacetime_nonzero", "mean_simplex"],
        readings=out,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")

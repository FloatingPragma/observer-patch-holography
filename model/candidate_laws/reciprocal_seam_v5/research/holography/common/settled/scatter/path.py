"""One primary, eight seats and real enrolled comparisons on fork 204."""

from functools import cache
from itertools import combinations, pairwise, product
from math import prod, sqrt

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ..ports import channel as p
from ..sky import sky

D, B, A, C, X, Z, U, T = HOMES = (p.D, p.B, p.A, p.C, p.X, p.Z, p.U, p.T)
V, H, Y = p.V, p.H, p.Y
STOCK = ((H, Y), (T, H), (U, T), (H, V), (T, H))
EDGES = ((D, B), (B, A), (A, C), (C, X), (X, Z), (C, U), (U, T))
PAIRS = tuple(combinations(range(4), 2))
BASIS = (np.eye(8)[:, ::2] - np.eye(8)[:, 1::2]) / sqrt(2)
QUARTER = ((1 - 1j) * np.eye(2) + (1 + 1j) * np.fliplr(np.eye(2))) / 2


def ready(charges):
    # Use the H neutral to generate the fair controls before clearing H.
    reg = p.registration()
    assert all(
        reg["rank_field"].get(f"{a}-{b}", reg["rank_field"].get(f"{b}-{a}"))
        for a, b in (*STOCK, *EDGES)
    )
    labels = {T: charges[0], U: charges[1], V: 0, H: 4, Y: 0}
    fields = {}
    path = []
    for i, j in STOCK:
        sector = p.law.Sector(
            [(i, j)], {i: labels[i], j: labels[j]}, [fields.get((i, j), 0)]
        )
        changed = dict(zip(sector.owners, sector.words[1], strict=True))
        assert (changed[i], changed[j]) == (labels[j], labels[i])
        labels.update(changed)
        fields[i, j] = int(sector.fluxes[1][0])
        path.append([i, j, fields[i, j], float(abs(sector.evolve(2)[1]) ** 2)])
    assert labels[U] == labels[T] == 0
    return path


@cache
def hardware():
    reg = sky.registration()
    p0 = ready((1, 1))
    assert all(ready(c) == p0 for c in product([1, 2, 3], repeat=2))
    fields = [f[1] for f in reg["edges"]] + [0, p0[2][2]]
    sector = p.law.Sector(EDGES, {i: 4 * int(i == D) for i in HOMES}, fields)
    assert len(sector.words) == 8 and all(list(w) == fields for w in sector.fluxes)
    pos = [
        next(k for k, w in enumerate(sector.words) if w[sector.owners.index(i)] == 4)
        for i in HOMES
    ]
    gates = []
    # Sector includes all seven links' electric term in every visit.
    assert np.allclose(sector.electric, 2 / 108)
    for k in range(len(fields)):
        u = expm(-1j * sector._generator([k]))[np.ix_(pos, pos)]
        gates.append(u * np.exp(1j * sector.electric[0]))
    return gates, fields, p0


def walk(word):
    gates = hardware()[0]
    v = np.eye(8)
    for j in word:
        v = gates[j] @ v
    return v


def visit(a, b):
    # Conjugate the last link of the unique path by complete exchanges.
    line = nx.shortest_path(nx.Graph(EDGES), HOMES[a], HOMES[b])
    edges = [
        next(j for j, v in enumerate(EDGES) if set(v) == {x, y})
        for x, y in pairwise(line)
    ]
    lower = tuple(j for j in edges[:-1] for _ in range(2))
    return lower + (edges[-1],) + lower[::-1]


def move(i, j):
    return visit(2 * i, 2 * j) + visit(2 * i + 1, 2 * j + 1)


def phase(i):
    return visit(2 * i, 2 * i + 1)


def analyze(axis):
    if axis == "Z":
        return ()
    pre = (phase(2) + phase(3)) * 3 if axis == "X" else ()
    return pre + move(0, 2) * 3 + move(1, 3) * 3


def reset(index):
    # A sharp result, including a failed preparation, is transported to C.
    return () if index == 3 else visit(index, 3) * 2


def prepare(index=3):
    # Start at C, follow both empty-helper heralds from the X− launch.
    v = walk(reset(index))[:, index].copy()
    for word in ((2, 3), (2, 2, 3, 3, 3, 2, 2)):
        v = walk(word) @ v
        v[4:] = 0
    assert abs(np.linalg.norm(v) ** 2 - 0.5) < 1e-12
    v = walk(visit(0, 2) * 2 + visit(1, 3) * 2) @ v
    assert abs(abs(np.vdot(v, BASIS[:, 0])) ** 2 - 0.5) < 1e-12
    return v * sqrt(2)


def extract(j):
    # Retain only the first place in each selected pair, after checking
    # all six other positions empty. Transfer these two sites to AC.
    selected = (2 * j, 4 + 2 * j)
    proj = np.diag([int(i in selected) for i in range(8)])
    word = visit(3, 4 + 2 * j) * 2
    if j == 0:
        word += visit(0, 2) * 2
    return (walk(word) @ proj @ BASIS)[2:4]


def checks():
    reg = sky.registration()
    gates, fields, p0 = hardware()
    for index in range(8):
        assert abs(np.vdot(prepare(index), BASIS[:, 0])) > 1 - 1e-12
    # A sharp retry leaves each current initial label and flux unchanged.
    # The local H,Y helper gives fair settings and returns by a full swap.
    assert abs(abs(p.pulse(0, 1)[1, 2]) ** 2 - 0.5) < 1e-12
    assert abs(abs(p.pulse(0, 2)[2, 1]) - 1) < 1e-12
    for k in range(4):
        z = np.eye(4, dtype=complex)
        z[k, k] = -1j
        assert abs(walk(phase(k)) @ BASIS - BASIS @ z).max() < 1e-12
    for i, j in PAIRS:
        z = np.eye(4, dtype=complex)
        z[np.ix_([i, j], [i, j])] = QUARTER
        assert abs(walk(move(i, j)) @ BASIS - BASIS @ z).max() < 1e-12
    for k, axis in enumerate(sky.AXES):
        transfer = walk(analyze(axis)) @ BASIS
        expected = np.kron(sky.PAULI[k], np.eye(2))
        signed = transfer.conj().T @ np.diag([1] * 4 + [-1] * 4) @ transfer
        assert abs(signed - expected).max() < 1e-12
        # A random j, no sharp read at the selected two sites.
        composed = np.zeros((4, 4), complex)
        for j in range(2):
            a, b = sky.effects(True, axis)
            composed += extract(j).conj().T @ (a - b) @ extract(j) / 2
        assert abs(composed - expected / 4).max() < 1e-12
    assert (
        abs(
            sum(extract(j).conj().T @ extract(j) / 2 for j in range(2)) - np.eye(4) / 4
        ).max()
        < 1e-12
    )
    assert abs(abs(gates[0][0, 1]) ** 2 - 0.5) < 1e-12
    assert abs(gates[0][0, 5]) < 1e-12
    return {
        "manifest": reg["manifest"],
        "extract": reg["extract"],
        "homes": [x + p.BASE for x in HOMES],
        "fields": fields,
        "ready": p0,
        "probability": prod(r[-1] for r in p0),
        "lengths": [len(move(*pair)) for pair in PAIRS],
        "analyzers": {a: len(analyze(a)) for a in sky.AXES},
    }

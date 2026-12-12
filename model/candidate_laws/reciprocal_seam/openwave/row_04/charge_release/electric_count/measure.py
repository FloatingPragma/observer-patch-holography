"""Disjoint electric listeners and one separate return interferometer."""

import argparse
import json
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from .....electric import repair_terms, swap_term
from ....row_29.forced_step.forced_step import archive, sphere_chart
from ...quantum_flight.launch import H, K
from .. import acquire as src

HERE = Path(__file__).resolve().parent
RECORD = HERE / "readings.json"
SENSORS = [
    6,
    8,
    14,
    25,
    29,
    33,
    35,
    37,
    41,
    45,
    47,
    49,
    50,
    53,
    58,
    63,
    66,
    67,
    76,
    78,
    84,
    87,
    88,
    97,
    100,
    104,
]
STARTS = (0, 150, 1024)
TRI = np.triu_indices(len(SENSORS))


def layout(f, contacts):
    graph = nx.Graph(f.edges)
    ends = {v for i in contacts for v in f.edges[i]}
    distance = nx.multi_source_dijkstra_path_length(graph, list(ends), weight=None)
    reach = [min(distance[s], distance[t]) for s, t in f.edges]
    assert len({s for i in SENSORS for s in f.edges[i]} - ends) == 52

    def rank(indices):
        dual = nx.Graph()
        dual.add_nodes_from(range(f.c.shape[1]))
        for j in indices:
            row = f.c[j]
            if row.any():
                assert sorted(row[row != 0]) == [-1, 1]
                dual.add_edge(*np.flatnonzero(row))
        return len(dual) - nx.number_connected_components(dual)

    assert nx.is_connected(graph)
    assert rank(SENSORS) == graph.number_of_edges() - len(graph) + 1 == 26
    assert all(rank(set(SENSORS) - {i}) == 25 for i in SENSORS)
    return dict(
        listeners=[f.edges[i] for i in SENSORS],
        distance=[reach[i] for i in SENSORS],
        ranks=[
            rank([i for i, r in enumerate(reach) if r >= k])
            for k in range(max(reach) + 1)
        ],
    )


def strings(x):
    return [[str(a) for a in row] for row in x.tolist()]


def sharp(f, contacts, extra):
    """Electric shifts from separate sharp transfers, oriented lower address first."""
    chart = sphere_chart("level1", "c2", *archive(1))
    c = sp.Matrix(f.c.astype(int))
    A = sp.diag(*(sp.Rational(a) for a in chart.areas))
    D = sp.zeros(80, 105)
    for i, (s, t) in enumerate(f.edges):
        D[s, i], D[t, i] = 1, -1
    q = sp.zeros(80, 1)
    for j in contacts:
        q[f.edges[j][0]] = -3
    for s in extra:
        q[s] = 1
    grad = D[1:, :].T * (D[1:, :] * D[1:, :].T).inv() * q[1:, :]
    assert D * grad == q and c.T * grad == sp.zeros(27, 1)
    assert D * c == sp.zeros(80, 27)
    e = sp.zeros(105, 29)
    for i, j in enumerate(SENSORS + contacts):
        w = swap_term(4, 1) if i < 26 else swap_term(5, 4)
        assert w.flux == (1 if i < 26 else 3)
        assert swap_term(w.left, w.right, w.flux).flux == 0
        e[j, i] = w.flux
    flux = sp.zeros(27, 29)
    shifts = []
    for _ in range(2):
        flux -= c.T * e / 3
        shift = c * A.inv() * flux / 3
        e += shift
        if not shifts:
            far = strings(shift[[f.edges.index((52, 56))], :26])[0]
        shifts.append(strings(shift[SENSORS, :]))
    return dict(far=far, differences=shifts, background=strings(grad[SENSORS, :]))


def bridge(f, action):
    j = f.edges.index((12, 16))
    assert nx.Graph(f.edges).degree(12) == 1 and not f.c[j].any()
    arms = repair_terms(6, 0, -3)
    blank = []
    for alpha in (0, np.pi / 2):
        amp = sum(
            float(w.amplitude) ** 2
            * np.exp(-1j * (H * w.flux**2 / (2 * action) + alpha * (w.flux == 0)))
            for w in arms
        )
        blank.append(abs(amp) ** 2)
    return src.quant(blank)


def products(field, d, L, phase, n, marked):
    M, R, norm = src.prepare(d, L, marked)
    base = (field @ field.T)[:, :, None, None] * R.T / norm
    data = []
    for k in range(n, n + 4):
        u = field @ (phase[:, None] ** k * d)
        w = u[:, :, None] + u[:, None, :].conj()
        joint = (
            base
            + np.einsum("ir,js,ji,pij,qij->pqrs", L, L.conj(), M, w, w, optimize=True)
            / norm
        )
        np.testing.assert_allclose(
            joint, joint.conj().transpose(1, 0, 3, 2), atol=1e-11, rtol=0
        )
        data.append(src.quant(src.stokes(joint[TRI])))
    return data


def run(manifest):
    f, d, angle, info = src.source(manifest)
    contacts = [p["seam"] for p in info["pairs"]]
    cal = sharp(f, contacts, info["extra"])
    data = dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        seed=info["seed"],
        design=src.native.sha(HERE / "DESIGN.md"),
        unit=src.S,
        contacts=info["pairs"],
        extra=info["extra"],
        array=layout(f, contacts),
        calibration=cal,
        banks={},
    )
    for name, action in (("registered", K), ("changed", 1.5 * K)):
        ratio = action / K
        field = f.field[SENSORS] * np.sqrt(ratio)
        displacements = d / np.sqrt(ratio)
        rows = {}
        for kind in (
            ("corrected", "marked", "raw") if name == "registered" else ("corrected",)
        ):
            L = src.Q if kind != "raw" else np.exp(-1j * angle[:, None] / ratio) * src.Q
            rows[kind] = {
                str(n): products(field, displacements, L, f.phase, n, kind == "marked")
                for n in (STARTS if kind == "corrected" else (150,))
            }
        data["banks"][name] = dict(blank=bridge(f, action), moments=rows)
    return data


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--offline", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    data = run(None if args.offline else src.native.MANIFEST)
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if args.write:
        with RECORD.open("x") as out:
            out.write(raw)
    else:
        src.require(RECORD.read_text() == raw, "readings changed")
    print(data["array"])

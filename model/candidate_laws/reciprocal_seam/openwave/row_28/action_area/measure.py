"""Measure paired action coefficients on the Level 202 two-cut survey."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
import json
from pathlib import Path

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.row_14.transfer_clock import gate
from model.candidate_laws.reciprocal_seam.openwave.row_28.quantum_words import survey
from model.candidate_laws.reciprocal_seam.openwave.row_28.redistribution.local.read import (
    certify,
)

HERE = Path(__file__).resolve().parent
HOME, L, R = 1597151118, 1597151106, 1597151113
A, B, D, E, G = 1597150785, 1597151107, 1597151115, 1597150790, 1597151119
PATHS = ([A, L, HOME, R, E], [B, L, HOME, G], [D, R, HOME, G], [A, L, B], [D, R, E])


def geometry(archive):
    ports = survey.HERE / "ports.json"
    data = json.loads(ports.read_text())
    assert (
        survey.digest(ports)
        == json.loads((survey.HERE / "readings.json").read_bytes())["survey_sha256"]
    )
    if archive:
        for cut in data["manifests"]:
            assert survey.acquire(archive / cut) == data["rows"]
    rows = dict(data["rows"])
    cols, counts, _ = survey.restore()
    edges = [
        (u, v)
        for u, row in rows.items()
        for v, _, code in row
        if code != 3 and v in rows
    ]
    graph = nx.Graph(edges)
    for i in (L, HOME, R):
        assert len(graph[i]) == 3
    return graph, rows, cols, counts, data["manifests"]


def first(cols, counts, d):
    """Early minus late mean difference after one step. The direct write cancels."""
    Bprime = [
        -F(2, n) * sum(c * d.get(e, 0) for e, c in col.items())
        for col, n in zip(cols, counts, strict=True)
    ]
    changes = {}
    for z, col in zip(Bprime, cols, strict=True):
        if z:
            for e, c in col.items():
                changes[e] = changes.get(e, 0) + z * c / 3
    return changes


def infer(cols, d, angle, reader, change):
    """Use only incidences, the current sign, the phase and the independent return."""
    touched = [j for j, col in enumerate(cols) if d.keys() & col.keys()]
    (f,) = [j for j in touched if reader in cols[j]]
    signs = {cols[f][e] * v for e, v in d.items()}
    assert len(signs) == 1 and reader not in d
    sig = signs.pop()
    assert abs(sig) == 1 and angle < 0
    return f, change / (2 * angle * cols[f][reader] * sig)


def trial(path, graph, cols, counts):
    balance, d, c = gate.reference(graph, list(path), 1)
    reverse, d_rev, r = gate.reference(graph, list(path[::-1]), 1)
    assert d_rev == {e: -v for e, v in d.items()} and r.phase == c.phase
    assert all(len([col for col in cols if e in col]) == 2 for e in d)
    (f,) = [j for j, col in enumerate(cols) if d.keys() <= col.keys()]
    touched = [j for j, col in enumerate(cols) if d.keys() & col.keys()]
    reader = min(
        e for e in cols[f] if e not in d and sum(e in cols[j] for j in touched) == 1
    )
    value = first(cols, counts, d)[reader]
    assert first(cols, counts, d_rev)[reader] == -value
    j, m = infer(cols, d, c.phase, reader, value)
    assert j == f and m == F(36, counts[f])
    altered = counts.copy()
    altered[f] *= 2
    doubled = first(cols, altered, d)[reader]
    assert infer(cols, d, c.phase, reader, doubled) == (f, m / 2)
    return d, dict(
        path=path,
        balances=[balance, reverse],
        impulse=[[i, j, v] for (i, j), v in d.items()],
        phase=str(c.phase),
        visibility_lower_ppm=c.visibility_ppm_lower,
        reader=list(reader),
        mean_change=str(value),
        face=f,
        magnetic_hessian=str(m),
        calibration_weight=str(F(counts[f], 6)),
        doubled_weight_control=str(doubled),
    )


def closed(graph, cols):
    # Previously surveyed face 15 has all three enrolled seams at every vertex.
    face = cols[15]
    path = [1597150344]
    for _ in range(len(face)):
        (nxt,) = [e[::v][1] for e, v in face.items() if e[::v][0] == path[-1]]
        path.append(nxt)
    assert len(set(path)) == 6 and path[-1] == path[0]
    assert all(len(graph[i]) == 3 for i in path)
    held = gate.support(graph, path[0], path[1:-1])
    tree = nx.Graph(pairwise(path[:-1]))
    tree.add_edges_from(
        nx.bfs_edges(graph.subgraph([path[0]] + held), path[0], sort_neighbors=sorted)
    )
    labels = dict.fromkeys(tree, 0)
    labels[path[0]] = 1
    labels.update(zip(held, [2, 3, 5], strict=True))
    initial = gate.fields(tree, labels)
    initial[tuple(sorted(path[-2:]))] = 0
    assert all(initial[e] == 0 for e in face)
    for direction in [1, -1]:
        out, d = gate.apply(labels, initial, list(pairwise(path[::direction])))
        assert out == labels and d == {e: -direction * x for e, x in face.items()}
        read = gate.compare(initial, d)
        assert read.phase == -F(1, 18)
    return dict(
        path=path,
        balance=held,
        phase=str(read.phase),
        visibility_lower_ppm=read.visibility_ppm_lower,
    )


def run(archive=None):
    graph, rows, cols, counts, manifests = geometry(archive)
    transfers, records = zip(
        *(trial(p, graph, cols, counts) for p in PATHS), strict=True
    )
    touched = {
        j for j, col in enumerate(cols) if any(d.keys() & col.keys() for d in transfers)
    }
    assert touched == {r["face"] for r in records} == {0, 1, 2, 5, 6}
    certify(rows, cols, counts, sorted(touched | {15}))
    for i in (L, HOME, R):
        fluxes = [
            [d.get((i, j), 0) - d.get((j, i), 0) for j in sorted(graph[i])]
            for d in transfers
        ]
        assert all(sum(f) == 0 for f in fluxes)
        assert [
            [sum(f[a] * f[b] for f in fluxes) for a in range(3)] for b in range(3)
        ] == [[2, -1, -1], [-1, 2, -1], [-1, -1, 2]]
    electric = -2 * sum(F(r["phase"]) for r in records)
    coeff = {r["face"]: F(r["magnetic_hessian"]) for r in records}
    weights = {j: F(counts[j], 6) for j in coeff}
    # Two balanced flux tests. The second row is in units of sqrt(3).
    columns = {
        0: (-1, 0),
        1: (-F(1, 2), F(1, 2)),
        2: (-F(1, 2), -F(1, 2)),
        5: (5, 0),
        6: (-3, 0),
    }
    assert all(sum(x) == 0 for x in zip(*columns.values(), strict=True))
    assert all(x * x + 3 * y * y == weights[j] ** 2 for j, (x, y) in columns.items())
    magnetic = sum(coeff[j] * weights[j] ** 2 for j in coeff)
    bound = 3 * sum(weights.values()) / (2 * electric * magnetic)
    extra = trial([L, HOME, R], graph, cols, counts)[1]
    assert F(extra["magnetic_hessian"]) == coeff[extra["face"]]
    return dict(
        closed_ring=closed(graph, cols),
        release="20261203-electric-seams-v1",
        manifests=manifests,
        centre=HOME,
        stations=[L, HOME, R],
        commissioned=list(records),
        extra_path=extra,
        electric=str(electric),
        magnetic=str(magnetic),
        lower_per_owner_in_sqrt3=str(bound),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    print(json.dumps(run(parser.parse_args().archive), indent=2))

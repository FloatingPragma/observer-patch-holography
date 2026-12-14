"""Three overlapping timing experiments, including a closed Level 4 preparation."""

from fractions import Fraction as F
from itertools import pairwise, product
import json
from pathlib import Path

import networkx as nx
import numpy as np

from ... import source
from ...dynamics import Sector
from ..rest_reference import step
from . import both_replies

OUT = Path(__file__).with_suffix(".json")
PATHS = {1: (12, 16, 0, 4, 8), 4: (291, 290, 481, 483, 480)}
POTENTIAL = {
    1: dict(
        enumerate(
            [
                3,
                0,
                1,
                0,
                3,
                2,
                0,
                2,
                3,
                0,
                3,
                2,
                6,
                4,
                4,
                4,
                5,
                4,
                2,
                4,
                1,
                2,
                2,
                2,
                0,
                1,
                4,
                1,
                3,
                4,
                4,
                4,
                4,
                4,
                4,
                4,
                3,
                1,
                2,
                1,
                3,
                2,
                4,
                3,
                3,
                3,
                3,
                3,
                3,
                4,
                4,
                4,
                1,
                3,
                2,
                1,
                2,
                2,
                0,
                1,
                4,
                3,
                1,
                4,
                1,
                3,
                2,
                2,
                4,
                4,
                4,
                4,
                3,
                4,
                4,
                4,
                0,
                2,
                1,
                1,
            ]
        )
    ),
    4: {288: 19, 291: 18, 290: 16, 481: 13, 483: 9, 480: 10, 482: 3},
}


def preparation(level):
    path = PATHS[level]
    pin, archive = (
        (source.DIGEST, source.ARCHIVE) if level == 1 else (step.PIN, step.DIGEST)
    )
    manifest = json.loads((source.RUNS / "manifest.json").read_bytes())
    row = next(
        r for r in manifest["runs"] if r["level"] == level and r["seed"] == source.SEED
    )
    file = source.RUNS / row["archive"]
    assert (
        manifest["release"] == source.RELEASE
        and row["archive_sha256"] == source.digest(file) == archive
    )
    with np.load(file) as z:
        rows = z["primary_rows"]
        ports, _ = source.native_inputs(z["neighbors"], z["reverse"], rows)
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    priority = {(i, j): int(ranks[i, k]) for i, row in enumerate(ports) for k, j in row}
    assert all(priority[b, a] == v > 0 for (a, b), v in priority.items())
    graph = nx.Graph(priority.keys())
    bridges = {frozenset(e) for e in nx.bridges(graph)}
    assert nx.is_tree(graph.subgraph(path))
    links = list(pairwise(path))
    phi = [POTENTIAL[level].get(i, 0) for i in range(len(ports))]
    field = {(i, j): phi[i] - phi[j] for i, j in priority}
    charge = {i: sum(field[i, j] for j in graph[i]) for i in graph}
    assert set(charge.values()) == {-3, 0, 1} and sum(charge.values()) == 0
    assert all(charge[i] == 1 for i in path)
    return dict(
        level=level,
        manifest_sha256=pin,
        archive_sha256=archive,
        holders=list(path),
        priorities=[priority[e] for e in links],
        bridges=[frozenset(e) in bridges for e in links],
        field=[field[e] for e in links],
        sum_squares=sum(field[e] ** 2 for e in graph.edges),
        positive=sorted(i for i, q in charge.items() if q == 1),
        negative=sorted(i for i, q in charge.items() if q == -3),
    )


def check_actions(row, start, length):
    """All columns of A and BA, including the native electric phase."""
    path = row["holders"][start : start + length]
    links = list(pairwise(path))
    seq = sorted(range(length - 1), key=lambda k: row["priorities"][k + start])
    values = tuple(row["field"][k + start] for k in seq)
    edges = [links[k] for k in seq]
    labels = list(product((1, 2, 3), repeat=length))
    index = {w: i for i, w in enumerate(labels)}
    ident = np.eye(3**length, dtype=complex)
    perm = ident.reshape((3,) * length + (-1,))
    gate = [
        (1 - 1j) * ident / 2
        + (1 + 1j) * perm.swapaxes(k, k + 1).reshape(ident.shape) / 2
        for k in range(length - 1)
    ]
    phase = np.exp(-1j * sum(t * t for t in values) / 108)
    a, b = phase * ident, phase * ident
    for k in range(length - 1):
        if k % 2 == start % 2:
            a = a @ gate[k]
        else:
            b = b @ gate[k]
    target = (a, b @ a)
    visited = set()
    for word in labels:
        if index[word] in visited:
            continue
        sector = Sector(edges, dict(zip(path, word, strict=True)), values)
        assert [[seq[k] for k in layer] for layer in sector.layers] == [
            sorted(range(start % 2, length - 1, 2), key=seq.index),
            sorted(range(1 - start % 2, length - 1, 2), key=seq.index),
        ]
        assert all(v == values for v in sector.fluxes)
        offsets = [sector.owners.index(i) for i in path]
        ids = [index[tuple(w[k] for k in offsets)] for w in sector.words]
        for j, col in enumerate(ids):
            v = np.zeros(len(ids), complex)
            v[j] = 1
            for n, x in enumerate(target, 1):
                result = np.zeros(len(labels), complex)
                result[ids] = sector.evolve(n, v)
                assert np.max(abs(result - x[:, col])) < 2e-13
            visited.add(col)
    assert len(visited) == len(labels)
    return len(visited)


def limits(upper=F(511, 500), cap=F(2)):
    # sum of a at each relay <= 2(L+cap-3)
    # P on one leg <= 1+a/2, combined P <= 3L+2(cap-3).
    return dict(
        radius_upper_strict=str(upper),
        mean_wait_at_most=str(cap),
        no_drift_radius_at_least=str((14 - 4 * cap) / 5),
        common_legs_radius_at_least=str((11 - 3 * cap) / 4),
        drift_exceeds=str((14 - 4 * cap - 5 * upper) / 2),
        stable_wait_exceeds=str((14 - 5 * upper) / 4),
        common_legs_wait_exceeds=str((11 - 4 * upper) / 3),
    )


def schedule(legs, phases):
    """Flat synthetic controls. Each row has two directed receipts into its relay."""
    entries = []
    for j, (left, right) in enumerate(phases):
        d = legs[j : j + 2]
        p = (1 + left, 1 - right)
        assert all(leg <= v <= 2 - leg for leg, v in zip(d, p, strict=True))
        # Earliest reply sent at final contact. Check first-bin sampling on both legs.
        assert all(max(v, 2 - v) - leg < 1 for leg, v in zip(d, p, strict=True))
        arrivals = [3 + t + x for t, x in zip(p, d, strict=True)]
        assert all(4 < v <= 5 for v in arrivals)
        h = sum(arrivals) / 2 - 2 * sum(d)
        entries.append(
            dict(
                length=str(sum(d)),
                incoming=list(map(str, p)),
                arrivals=list(map(str, arrivals)),
                mean_wait=str(h),
            )
        )
    drift = max(abs(row[1] - nxt[0]) for row, nxt in pairwise(phases))
    return dict(triples=entries, drift=str(drift))


def read():
    rows = []
    for level in PATHS:
        row = preparation(level)
        row["checked_columns"] = [check_actions(row, j, 3) for j in range(3)] + [
            check_actions(row, 0, 5)
        ]
        rows.append(row)
    return dict(
        release=source.RELEASE,
        seed=source.SEED,
        charts=rows,
        isolated_echo_sha256=source.digest(both_replies.OUT),
        limits=limits(),
        controls={
            "shared": schedule([F(27, 40)] * 4, [(F(0), F(0))] * 3),
            "retimed": schedule(
                [F(1001, 2000)] * 4, [(F(-499, 1000), F(499, 1000))] * 3
            ),
            "sharp_common": schedule(
                [F(5, 8)] * 4, [(F(k, 8), F(k + 2, 8)) for k in (-3, -1, 1)]
            ),
        },
        measured_phase_drift=None,
        gravity_inferred=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))

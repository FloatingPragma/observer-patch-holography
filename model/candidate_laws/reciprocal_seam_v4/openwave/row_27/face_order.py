"""Order from signed first-write comparisons, then a disjoint-aperture clock test."""

from fractions import Fraction as Q
from functools import cache
from itertools import pairwise, product
import json
from math import lcm
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse import csr_matrix

from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as field
from ..rest_reference import step

OUT = Path(__file__).with_suffix(".json")
PORTS = ((2660, 3736), (3763, 3762), (3769, 3774), (3727, 3725))


@cache
def apparatus():
    registration = step.wire(False)
    name = f"level4-seed{field.SEED}"
    g, rev, active = field.archive(4)
    chart = field.sphere_chart(name, "registered", g, rev, active)
    assert (
        len(chart.owners),
        len(chart.seams),
        chart.faces,
        chart.bridges,
    ) == field.COLLIDER[name]
    owners = sorted(registration["holders"])
    ports = [(i, int(j)) for i in owners for j in g[i]]
    assert len(ports) == 600 and active[owners].all()
    entries = [(e, f, z) for f, row in enumerate(chart.curl) for e, z in row.items()]
    i, j, v = zip(*entries, strict=True)
    c = csr_matrix((v, (i, j)), shape=(len(chart.seams), chart.faces))
    rows = c[[chart.index[tuple(sorted(p))] for p in ports]]
    bank = rows.multiply([[1 if i < j else -1] for i, j in ports]).tocsr()
    assert (np.diff(bank.indptr) == 2).all()
    return registration, chart, c, ports, bank


def comparisons(chart, bank):
    """Integer matrix proportional to the signed electric contrasts."""
    used = set(bank.indices)
    d = [1 / (3 * a) if j in used else Q(1) for j, a in enumerate(chart.areas)]
    k = lcm(*(x.denominator for x in d))
    weights = np.array([int(x * k) for x in d], dtype=np.int64)
    assert 2 * k < 10**8 and all(v > 0 for v in weights)
    return (bank.multiply(weights) @ bank.T).toarray()


def decode(owners, taps, signed):
    """No neighbour IDs or path indices. Input ports grouped by owner."""
    den = np.outer(taps.diagonal(), taps.diagonal())
    assert den.min() > 0
    eq = taps * taps == den
    if signed:
        eq &= taps < 0
    rows = eq.reshape(len(owners), 3, len(owners), 3).any(axis=(1, 3))
    pairs = [
        (owners[i], owners[j]) for i, j in zip(*np.where(np.triu(rows, 1)), strict=True)
    ]
    graph = nx.Graph(pairs)
    a, b = sorted((i for i in owners if graph.degree[i] == 1), reverse=True)
    paths = [x for x in nx.all_simple_paths(graph, a, b) if len(x) == len(owners)]
    return pairs, paths


def legs(chart, bank):
    """First three transfer coefficients from full seam incidence."""
    selected = bank.toarray()
    assert not np.any(np.sum(abs(selected), axis=0) > 1)
    out = {}
    for i, j in product((0, 1), (2, 3)):
        p = {int(f): Q(selected[i, f].item()) for f in np.flatnonzero(selected[i])}
        for t in range(1, 4):
            q = {f: v / (3 * chart.areas[f]) for f, v in p.items()}
            z = sum(selected[j, f].item() * v for f, v in q.items())
            if z:
                out["ABCD"[i] + "ABCD"[j]] = {
                    "tap": str(z),
                    "first": 2 * t,
                    "echo": str(z * z),
                }
                break
            # Only the highest power of -C' C D / 3 contributes at a first arrival.
            next_p = {}
            for f, v in q.items():
                for seam, sign in chart.curl[f].items():
                    for u, h in chart.sides[seam]:
                        next_p[u] = next_p.get(u, 0) - sign * h * v / 3
            p = next_p
    return out


def report():
    reg, chart, _, ports, bank = apparatus()
    owners = sorted(reg["holders"])
    taps = comparisons(chart, bank)
    pair, paths = decode(owners, taps, True)
    blind, alts = decode(owners, taps, False)
    (path,) = paths
    assert path == step.SITES and len(alts) == 2
    adjacent = {tuple(sorted(x)) for x in pairwise(path)}
    a, b = np.triu_indices(len(taps), 1)
    num = taps[a, b] ** 2
    den = taps[a, a] * taps[b, b]
    gap = max(Q(int(x), int(y)) for x, y in zip(num, den, strict=True) if 0 < x < y)
    wide = json.loads(
        Path(__file__).parent.parent.joinpath("row_26/wide_push.json").read_text()
    )
    assert wide["archive"] == reg["archive_sha256"]
    changes = []
    for trial in wide["trials"]:
        d = np.subtract(trial["end"]["live"], trial["end"]["blank"])
        changes.append(float(4 * sum(d[path.index(PORTS[0][0]) + 1 :])))
    return dict(
        release=reg["release"],
        seed=reg["seed"],
        level=4,
        manifest=reg["manifest_sha256"],
        archive=reg["archive_sha256"],
        scope="Stopped handoff, matched continuing field writes",
        signed_edges=len(pair),
        sign_blind_edges=len(blind),
        extra=sorted(set(pair) - adjacent),
        blind_extra=sorted(set(blind) - set(pair)),
        ambiguous=[x for i, x in enumerate(path) if alts[0][i] != alts[1][i]],
        max_imperfect_squared=str(gap),
        path=path,
        ports=PORTS,
        terminal_changes=changes,
        legs=legs(chart, bank[[ports.index(x) for x in PORTS]]),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))

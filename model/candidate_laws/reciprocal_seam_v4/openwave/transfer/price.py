"""Test transfer of the frozen four-holder bank and the neutral path price."""

from hashlib import sha256
from itertools import combinations, pairwise
import json
from pathlib import Path

import numpy as np

from ... import source
from ...dynamics import Sector
from ...research.free_records.box import cli
from ..calibration import locality


FROZEN = Path(locality.__file__).with_suffix(".json")
SITES = (27, 24, 2, 5, 21)
PRIORITY = (12, 23, 10, 11)
LOOP = (5, 21, 23, 20, 6, 7, 5)
FIVE = ((3, 4), (6, 2), (8, 1), (0, 8), (9, 1), (1, 8), (3, 5), (4, 3), (0, 6))
FOUR = ((2, 3), (4, 1), (1, 5), (0, 5))


def wiring(mounted):
    meta = locality.wiring(mounted)
    runs = json.loads((source.RUNS / "manifest.json").read_bytes())
    fixed = next(
        r for r in runs["runs"] if r["level"] == 1 and r["seed"] == meta["seed"]
    )
    with np.load(source.RUNS / fixed["archive"]) as a:
        rows = a["primary_rows"]
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], rows)
    depths = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    links = {(i, j): int(depths[i, s]) for i, row in enumerate(ports) for s, j in row}
    for i, j in [*pairwise(SITES), *pairwise(LOOP)]:
        assert links[i, j] == links[j, i] > 0
    assert tuple(links[p] for p in pairwise(SITES)) == PRIORITY
    return meta


def build(n, shift=0, neutral=False):
    assert n in (4, 5)
    ids = SITES[-n:]
    tags = [0, 4, 4, 0, 0] if neutral else [1, 5, 5, 1, 1]
    bonds = list(pairwise(ids))
    profile = [0, 0, 0, shift] if neutral else [1, -2, -5, -3 + shift]
    order = sorted(range(n - 1), key=lambda i: PRIORITY[5 - n + i])
    edges = tuple(bonds[j] for j in order)
    s = Sector(
        edges,
        dict(zip(ids, tags[-n:], strict=True)),
        tuple(profile[5 - n + j] for j in order),
    )
    pairs = list(combinations(range(n), 2))
    where = [
        next(
            i
            for i, w in enumerate(s.words)
            if tuple(j for j, h in enumerate(ids) if w[s.owners.index(h)] in (4, 5))
            == pair
        )
        for pair in pairs
    ]
    unit = np.eye(len(where))
    u = np.column_stack([s.evolve(2, v) for v in unit])[np.ix_(where, where)]
    fields = np.array(s.fluxes)[where][:, np.argsort(order)]
    for pair, f in zip(pairs, fields, strict=True):
        charges = {} if neutral else {27: 1, 7: 1, 23: 1, 20: 1}
        charges.update(
            {
                owner: 0 if neutral else (-3 if j in pair else 1)
                for j, owner in enumerate(ids)
            }
        )
        exterior = {} if neutral else {(5, 7): -1, (21, 23): -2, (23, 20): -1}
        if not neutral and n == 4:
            exterior[24, 27] = -1
        writes = [*exterior.items(), *zip(bonds, f, strict=True)]
        writes.extend((p, shift) for p in pairwise(LOOP) if p != (5, 21))
        for (a, b), value in writes:
            charges[a] = charges.get(a, 0) - value
            charges[b] = charges.get(b, 0) + value
        assert not any(charges.values())
    return s, where, u, fields.tolist()


def neutral_price():
    unit = np.eye(10)
    pairs = list(combinations(range(5), 2))
    swaps = []
    for j in range(4):
        swap = {j: j + 1, j + 1: j}
        idx = [pairs.index(tuple(sorted(swap.get(i, i) for i in p))) for p in pairs]
        swaps.append(unit - unit[idx])
    q = np.zeros((10, 10), complex)
    for j, x in enumerate(swaps):
        adj = [i for i in (j - 1, j + 1) if 0 <= i < 4]
        if j % 2:
            q += (2 - len(adj)) * x
        else:
            gate = unit - (1 + 1j) * x / 2
            q += (2 - len(adj) / 2) * x
            for k in adj:
                q += gate.conj().T @ swaps[k] @ gate
    return q


def report(n, shift, neutral, q):
    s, where, u, links = build(n, shift, neutral)
    allowed = [p for p in combinations(range(len(where)), 2) if abs(q[p]) > 1e-13]

    def meter(v):
        p = abs(v) ** 2
        value = float(p @ q.diagonal().real)
        odd = []
        for i, j in allowed:
            a, b = [float(abs(v[i] - z * v[j]) ** 2 / 2) for z in (1, 1j)]
            half = (p[i] + p[j]) / 2
            value += float(2 * (q[i, j] * complex(half - a, b - half)).real)
            odd.append([a, b])
        assert abs(value - np.vdot(v, q @ v)) < 1e-12
        return dict(position=p.tolist(), odd=odd, value=value)

    launch = 0 if n == 4 else 4
    series = [
        meter(s.evolve(t, np.eye(len(where))[where[launch]])[where]) for t in (0, 2, 4)
    ]
    return dict(
        fields=links,
        launch=launch,
        settings=[list(p) for p in allowed],
        series=series,
        drift_norm=float(np.linalg.norm(u.conj().T @ q @ u - q, ord=2)),
        error_factor=float(
            np.abs(q.diagonal()).sum() + 4 * np.triu(abs(q.real) + abs(q.imag), 1).sum()
        ),
    )


def read(mounted=False):
    meta = wiring(mounted)
    raw = FROZEN.read_bytes()
    saved = json.loads(raw)
    assert saved["manifest_sha256"] == meta["manifest_sha256"]
    frozen = saved["charged"]
    q = np.array(frozen["real"]) + 1j * np.array(frozen["imag"])
    control = neutral_price()
    return dict(
        release=meta["release"],
        manifest_sha256=meta["manifest_sha256"],
        frozen_sha256=sha256(raw).hexdigest(),
        sites=list(SITES),
        priority=list(PRIORITY),
        circulation=list(LOOP),
        original=report(4, 0, False, q),
        changed=report(4, 1, False, q),
        extended=report(5, 0, False, control),
        neutral=report(5, 0, True, control),
        neutral_loop=report(5, 1, True, control),
    )


if __name__ == "__main__":
    cli(read, __file__)

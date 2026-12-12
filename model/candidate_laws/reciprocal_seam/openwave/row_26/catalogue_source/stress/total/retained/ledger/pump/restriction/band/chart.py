"""Bounded replay of the five rings needed to certify two local modes."""

from contextlib import ExitStack
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct
import networkx as nx
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump import (
    read as pump,
)

HERE = Path(__file__).resolve().parent
m = pump.r.price.send.m
NAMES = {
    "keys.u64": "Q",
    "neighbors.u32": "3I",
    "reverse.u8": "3B",
    "rows.u8": "48B",
    "core-mask.u8": "B",
}
ORIGIN = 275696


def archive(stack):
    root = m.ARCHIVE / m.RUN
    raw = (root / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == m.PIN and json.loads(raw)["release"] == m.RELEASE
    access = [
        (stack.enter_context((root / "material" / k).open("rb")), Struct("<" + f))
        for k, f in NAMES.items()
    ]

    def load(i):
        values = []
        for file, fmt in access:
            file.seek(fmt.size * i)
            values.extend(fmt.unpack(file.read(fmt.size)))
        assert values[-1] == values[-2] == 1
        return values[:7] + values[11:15]

    return load


def build(load, depth=5):
    data = {}

    def row(i):
        if i not in data:
            assert len(data) < 900
            data[i] = load(i)
        return data[i]

    assert row(ORIGIN)[0] == 1360241572
    p, C, _ = pump.chart()

    G = nx.Graph()

    def mate(d):
        i, j = d
        a = row(i)
        u, v = a[1 + j], a[4 + j]
        b = row(u)
        assert (b[1 + v], b[4 + v]) == d
        assert a[7 + j] >> 4 in (0, 1, 3) and b[7 + v] >> 4 in (0, 1, 3)
        yes = a[7 + j] >> 4 != 3
        assert yes == (b[7 + v] >> 4 != 3) == bool((a[10] >> j) & (b[10] >> v) & 1)
        if yes:
            G.add_edge(i, u)
        return (u, v), yes

    cells = {}
    contours = []

    def face(d):
        if d not in cells:
            stack = [d]
            work = []
            index = len(contours)
            while stack:
                f = stack.pop()
                if f in cells:
                    assert cells[f] == index
                    continue
                e = f
                for count in range(6):
                    assert e not in cells
                    cells[e] = index
                    work.append(e)
                    t, open_ = mate(e)
                    if not open_:
                        stack.append(t)
                    e = (t[0], (t[1] + 1) % 3)
                    if e == f:
                        break
                assert f == e and count == 5
            contours.append(work)
        return cells[d]

    @lru_cache(None)
    def near(i):
        adj = []
        for e in contours[i]:
            t, yes = mate(e)
            j = face(t)
            if i != j:
                assert yes
                adj.append(j)
        return adj

    # Recover 77348 from its oriented first registered contact. The seed
    # owner is already in the certified home component.
    start = face((ORIGIN, 1))
    shared = next(k for k in near(start) if len(contours[k]) > 6)

    def key(d):
        return (row(d[0])[0], d[1])

    seeds = [
        i
        for i in set(near(shared))
        if any(key(d) == tuple(p["taps"][0][:2]) for d in contours[i])
    ]
    assert len(seeds) == 1
    front = set(seeds)
    done = set()
    fs = []
    shells = []
    for _ in range(depth + 1):
        shell = sorted(front)
        shells.append(len(shell))
        done.update(shell)
        fs.extend(shell)
        front = {u for v in shell for u in near(v)} - done
    assert nx.is_connected(G) and set(G) == set(data)
    assert shells == [1, 2, 22, 34, 49, 55][: depth + 1]
    # Cross-check the signed chart and all 166 previously registered taps.
    taps = {key(d): i for d, i in cells.items()}
    rel = {}
    for t, left, right in zip(p["taps"], p["left"], p["right"], strict=True):
        for dart, j in [(t[:2], left), (t[3:5], right)]:
            b = taps[tuple(dart)]
            if j >= 0:
                assert rel.setdefault(j, b) == b and len(contours[b]) == p["corners"][j]
            else:
                assert b not in fs[:25]
    assert rel[0] == fs[0] and rel[1] == start and set(rel.values()) == set(fs[:25])
    mass = [len(contours[f]) // 6 for f in fs]
    B = np.zeros((len(fs), len(fs)), dtype=int)
    D = np.zeros(len(fs), dtype=int)
    for i, f in enumerate(fs):
        assert len(near(f)) <= 6 * mass[i]
        for y in near(f):
            if y in done:
                B[i, fs.index(y)] -= 1
                B[i, i] += 1
            else:
                D[i] += 1
    assert np.array_equal(B, B.T) and not any(D[: sum(shells[:-1])])
    assert nx.is_connected(nx.from_numpy_array(B)) and D.sum() > 0
    old = [fs.index(rel[i]) for i in range(25)]
    full = B + np.diag(D)
    assert np.array_equal(full[np.ix_(old, old)], np.array(C.T * C, int))
    return data, shells, mass, B, D


def chart(full=False, depth=5):
    path = HERE / "contacts.json"
    contacts = json.loads(path.read_bytes())
    with ExitStack() as stack:
        load = archive(stack) if full else lambda i: contacts[str(i)]
        rows, shells, mass, B, D = build(load, depth)
    assert all(contacts[str(i)] == r for i, r in rows.items())
    if depth == 5:
        assert len(rows) == len(contacts)
    return shells, mass, B, D


if __name__ == "__main__":
    with ExitStack() as files:
        rows, *_ = build(archive(files), 5)
    print(json.dumps(rows, sort_keys=True, separators=(",", ":")))

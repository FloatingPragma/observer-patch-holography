"""Separate two paid input trains, then challenge the same receiver on two releases."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "joint" / "recurring_charge" / "acquire.py"))
sphere = LAB["sphere"]
counts, delta, mounted = (LAB[name] for name in ("counts", "delta", "mounted"))
H = 32676887
C, A, B = sphere.chart(H)
cc = sphere.chart(C)
M, N = (cc[(cc.index(H) + i) % 3] for i in (1, 2))


def opening(width, priority, phase):
    sites = {H, A, B, C, M, N}
    for _ in range(width):
        sites |= {v for u in sites for v in sphere.chart(u)}
    mesh = sphere.native_map(sites)
    ids = {2 * h + j: 2 * i + j for i, h in enumerate(mesh.names) for j in (0, 1)}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    for u in (A, B, H, C):
        stock[ids[u]] = 1
    for u in (A, B):
        hand[ids[u]] = sphere.chart(u).index(H)
    hand[ids[H]] = (sphere.chart(H).index(C) - phase) % 3
    hand[ids[C]] = cc.index(M)
    order = mesh.priority.copy() if priority else np.sort(mesh.near, axis=1)
    order[order == mesh.sink] = -1
    cold = sphere.Settlement(
        replace(
            mesh, stock=stock, hand=hand, priority=order, mask=np.zeros_like(mesh.mask)
        )
    ).advance()
    assert cold.settled and not counts(cold).any()
    names = {i: u for u, i in ids.items()}
    return cold, ids, names


def trial(cold, ids, names, p, q, mode, charts):
    source = [A] * p + [B] * q
    if mode == "reverse":
        source.reverse()
    # One complete source turn pays H once and the two side stations once each.
    if mode == "bypass":
        grants = [v for u in source for v in sphere.chart(u)]
    else:
        grants = [u for u in source for _ in range(3)]

    def give(parent, funding):
        homes = [ids[u] for u in funding]
        copy = sphere.reserve(parent, homes)
        sphere.advance_reserved(copy, homes, limit=0)
        return copy

    def take(bank, previous):
        result = delta(bank, previous)
        for label in result:
            u = int(label)
            incoming = [names[int(i)] for i in bank.priority[ids[u]] if i >= 0]
            doors = list(sphere.chart(u))
            assert set(incoming) == {v for v in doors if not sphere.drain(v // 2)}
            assert all(
                bank.near[ids[u], k]
                == (bank.a.sink if sphere.drain(v // 2) else ids[v])
                for k, v in enumerate(doors)
            )
            assert charts.setdefault(label, [doors, incoming]) == [doors, incoming]
        return result

    def exhaust(bank, u):
        before = counts(bank)
        issued = 0
        while (err := mounted(bank, [ids[u]])) == 0:
            issued += 1
            assert issued <= 6
        assert err == 8
        return [int(err), take(bank, before)]

    def bid(bank, u):
        # Two reserved units permit the same task on the empty catcher.
        local = ids[u]
        sample = sphere.reserve(bank, [local, local])
        out = []
        for n in range(3):
            if n:
                sphere.advance_reserved(sample, [local], limit=0)
            before = counts(sample)
            err = int(mounted(sample, [local]))
            out.append([err, take(sample, before)])
            if err == 0:
                return out
            assert err == 8
        raise AssertionError(u)

    bank = give(cold, grants)
    before = counts(bank)
    if mode != "bypass":
        for u in source:
            assert mounted(bank, [ids[u]] * 3) == 0
    incoming = take(bank, before)
    free = sphere.reserve(bank, [])
    before = counts(free)
    free.advance()
    assert free.settled and not free.stock[free.a.sink]
    natural = take(free, before)
    forward = exhaust(bank, H)
    out = exhaust(bank, C)
    return dict(
        grants=grants,
        incoming=incoming,
        forward=forward,
        out=out,
        bids=[bid(bank, u) for u in (M, N)],
        natural=natural,
        distributor=[bid(t, C) for t in (cold, bank, free)],
        natural_bids=[bid(free, u) for u in (M, N)],
    )


def run(width):
    panels = []
    for priority in range(2):
        charts, rows = {}, {}
        for phase in range(3):
            cold, ids, names = opening(width, priority, phase)
            for total in range(7):
                for p in range(total + 1):
                    q = total - p
                    for mode in ("sources", "reverse", "bypass"):
                        rows[f"{phase}/{p}/{q}/{mode}"] = trial(
                            cold, ids, names, p, q, mode, charts
                        )
        panels.append(dict(charts=charts, rows=rows))
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to store a missing book.")
    data = run(4)
    assert data == run(7)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("504 exposures agree on widths 4 and 7.")

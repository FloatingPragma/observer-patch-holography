"""Native recombiner on the two registered Level 202 routes."""

from collections import deque
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent
A = run_path(str(ORIGINAL / "capture.py"))
BASE = A["BASE"]
TAILS = (
    (390, 389, 412, 415, 408, 397, 210, 215, 208, 233, 168, 175, 170, 237),
    (1640, 1617, 1622, 1619, 1628, 1605, 1606, 1603, 164, 189, 190, 187, 170, 237),
)
S, F, J, C, PILOT, W = 158, 155, 170, 237, 248, 238


def distances(graph, start, excluded):
    d = {start: 0}
    pending = deque([start])
    while pending:
        u = pending.popleft()
        for v in graph[u]:
            if v not in d and v not in excluded:
                d[v] = d[u] + 1
                pending.append(v)
    return d


def acquire():
    op = BASE["prepare"](202)
    ids = {2 * h + k: 2 * j + k for j, h in enumerate(op.names) for k in (0, 1)}
    names = {i: int(u) for u, i in ids.items() if op.active[i]}
    graph = {
        u: tuple(names[int(v)] for v in op.near[i] if int(v) in names)
        for i, u in names.items()
    }
    avoid = set([S]).union(*A["ROUTES"]) - {390, 1640}
    d, b = (distances(graph, u, avoid | {v}) for u, v in ((390, 1640), (1640, 390)))
    radius = min(max(d[v], b[v]) for v in d.keys() & b.keys())
    assert radius == 12
    paths = [(S, *r, *t[1:]) for r, t in zip(A["ROUTES"], TAILS, strict=True)]
    assert all(len(p) == 26 and len(set(p)) == 26 for p in paths)
    assert set(paths[0]) & set(paths[1]) == {S, F, J, C}
    assert set(A["PILOT"] + A["WATCH"]).isdisjoint(set().union(*TAILS))
    assert set().union(*paths) & {
        names[int(i)] for i in op.sources if int(i) in names
    } == {S}
    watched = (F, 390, 1640, 175, 187, J, C, PILOT, W)
    priority = {
        u: tuple(names.get(int(v)) for v in op.priority[ids[u]]) for u in watched
    }
    old = json.loads(gzip.decompress((ORIGINAL / "books.json.gz").read_bytes()))["rows"]
    ready = op.hand.copy()
    for path in (*paths, (C, W), (PILOT, C)):
        for u, v in zip(path, path[1:]):
            ready[ids[u]] = list(op.near[ids[u]]).index(ids[v])
    results = {}
    for path, opened, funded, bit in product(paths, (0, 1), (0, 1), (0, 1)):
        hand = ready.copy()
        hand[ids[F]] = list(op.near[ids[F]]).index(ids[path[2]])
        inventory = op.active.astype(np.int32)
        inventory[ids[C]] = inventory[ids[W]] = 0
        for u in A["WATCH"]:
            inventory[ids[u]] = 0
        if not opened:
            inventory[ids[J]] = 0
        mask = op.mask.copy()
        mask[op.sources[0]] = 0
        mask[ids[S]] = bit
        bank = BASE["Settlement"](replace(op, stock=inventory, hand=hand, mask=mask))
        funds = [ids[S]] * funded
        bank = A["reserve"](bank, funds)
        A["advance_reserved"](bank, funds, limit=0)
        events = []
        while not bank.settled:
            c, d = bank.credit.copy(), bank.debit.copy()
            bank.advance(limit=1)
            pay = np.flatnonzero(bank.debit != d).tolist()
            get = np.flatnonzero(bank.credit != c).tolist()
            assert len(pay) == len(get) <= 1
            if pay:
                i, j = pay[0], get[0]
                events.append(
                    [names[i], names[j], int(bank.words(i)[-1]), int(bank.words(j)[-1])]
                )
        expected = (path if opened else path[:-1]) if funded else ()
        assert [e[:2] for e in events] == [list(t) for t in zip(expected, expected[1:])]
        assert bank.stock[-1] == 0
        archive = old[f"{path[2]}/0/{funded}/{bit}"]["science"]
        for k, (u, v, out, got) in enumerate(events[:12], 1):
            assert [k, bytes([out]).hex()] in archive[str(u)] and [
                k,
                bytes([got]).hex(),
            ] in archive[str(v)]
        books = {u: bank.words(ids[u]).tobytes().hex() for u in watched}
        assert books[C] == (
            bytes([3 + priority[C].index(J) + 8 * bit]).hex()
            if opened and funded
            else ""
        )
        jobs = []
        for bid in (0, 1, 2):
            offer = [ids[C]] * bid
            child = A["reserve"](bank, offer)
            A["advance_reserved"](child, offer, limit=0)
            job = BASE["pay"](child, ids[C])
            jobs.append(job)
            if job is not None:
                assert child.credit[ids[W]] == child.debit[ids[C]] == 1
        assert next(i for i, x in enumerate(jobs) if x is not None) == (
            1 if opened and funded else 2
        )
        signal = [ids[PILOT]]
        clock = A["reserve"](bank, signal)
        A["advance_reserved"](clock, signal, limit=0)
        mark = BASE["pay"](clock, ids[PILOT])
        assert mark is not None and clock.words(ids[C])[-1] == 3 + priority[C].index(
            PILOT
        )
        results[f"{path[2]}/{opened}/{funded}/{bit}"] = dict(
            events=events,
            science=books,
            bids=jobs,
            pilot=mark,
            closedBook=clock.words(ids[C]).tobytes().hex(),
            closureCredit=int(clock.credit[ids[C]]),
        )
    return dict(
        radius=radius,
        graphSize=len(graph),
        paths=paths,
        priority=priority,
        results=results,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print("16 native preparations, 48 bids, 16 pilot marks, both 25-contact arms.")

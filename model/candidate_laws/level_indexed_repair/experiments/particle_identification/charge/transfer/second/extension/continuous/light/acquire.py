"""A counted optical release after a common catch, with ordinary guide controls."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[5] / "photon"
lab = run_path(str(HERE.parent / "acquire.py"))
P = lab["physical"]
bench = run_path(str(PHOTON / "field_release/acquire.py"))["BENCH"]
prices = lab["base"]["common"]["prices"]
Y = lab["Y"]
IN = 32674310
ARM = lab["ARMS"]
SOURCES = [p[0] for p in ARM]
GUIDE = json.loads(
    gzip.decompress((PHOTON / "charged_target/guide.json.gz").read_bytes())
)
OLD = json.loads(gzip.decompress((PHOTON / "field_release/books.json.gz").read_bytes()))
GUIDE = GUIDE[:-1] + [32676879, 32676876, 32676889]
RAILS = [
    [32676894, 32676893, 32676868],
    [32676866, 32676871, 32676868],
]
READY = {Y: IN}
for path in ARM:
    for a, b in zip(path, path[1:]):
        READY.setdefault(a, b)
TESTED = sorted(READY.keys() | {32674328, 33360898})


@cache
def mounting(width):
    sites = set(GUIDE) | set(map(int, OLD["rosters"])) | set(TESTED) | {33363992}
    for arm in RAILS:
        sites.update(arm)
    for _ in range(width - 1):
        sites |= {v for u in sites for v in P.chart(u)}
    mesh = P.native_map(sites)
    order = np.sort(mesh.near, axis=1)
    order[order == mesh.sink] = -1
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    return replace(mesh, priority=order, mask=np.zeros_like(mesh.mask)), ids


def prepare(width, turn, rail, miss):
    mesh, ids = mounting(width)
    hand = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    _, loc, _, optical = bench["base"](15, 2, turn)
    for u in map(int, OLD["rosters"]):
        stock[ids[u]] = 1
        hand[ids[u]] = optical[loc(u)]
    for j, u in enumerate(bench["SHUTTERS"]):
        stock[ids[u]] = int(j % 3 == 2 and not (miss and j == 2))
    for u, v in READY.items():
        stock[ids[u]] = int(u not in (IN, Y))
        hand[ids[u]] = P.chart(u).index(v)
    for arm in RAILS:
        for u in arm:
            stock[ids[u]] = 1
    trail = GUIDE + RAILS[rail]
    for u, v in zip(trail, trail[1:] + [Y]):
        stock[ids[u]] = 1
        hand[ids[u]] = P.chart(u).index(v)
    return P.Settlement(replace(mesh, stock=stock, hand=hand)).advance(), ids


def payment(parent, ids, source):
    grant = [] if source is None else [ids[source]]
    bank = P.reserve(parent, grant)
    P.advance_reserved(bank, grant)
    start = parent.credit + parent.debit
    entries = {}
    for i in np.flatnonzero(start != bank.credit + bank.debit):
        u = int(2 * bank.a.names[i // 2] + int(i) % 2)
        entries[u] = bank.words(i)[int(start[i]) :].tobytes().hex()
    assert bank.settled and bank.stock.max() <= 1
    return bank, entries


def run(width):
    roster = {}
    heads = {}
    rows = {}
    panels = {}
    approach = {}
    for turn in (1, -1):
        for rail in (0, 1):
            for mode in ("shot", "miss", "local", "empty"):
                if mode != "shot" and (rail or turn < 0):
                    continue
                blank, ids = prepare(width, turn, rail, mode == "miss")
                for fill in (IN, 32674309, 32674335):
                    if fill != IN and mode != "shot":
                        continue
                    ready, opening = payment(blank, ids, fill)
                    for source in (
                        [None] if mode == "empty" else SOURCES[int(fill != IN) :]
                    ):
                        caught, catch = payment(ready, ids, source)
                        label = f"{fill}/{source}"
                        if label not in panels:
                            panels[label] = [
                                prices(bank, ids, TESTED, roster, through_cost=True)
                                for bank in (blank, ready, caught)
                            ]
                        shot = 32676868 if mode == "local" else 1940
                        end, events = payment(caught, ids, shot)
                        # Store an identical long prefix once. Test equality before pooling.
                        head = {
                            u: events.pop(u)
                            for u in list(events)
                            if u not in READY
                            and u not in (32674328, 33360898, 33363992)
                        }
                        key = f"{turn}/{rail}/{mode}"
                        if key not in approach:
                            approach[key] = [
                                prices(
                                    bank,
                                    ids,
                                    [32676889, 32676894, 32676866],
                                    roster,
                                    through_cost=True,
                                )
                                for bank in (caught, end)
                            ]
                        assert heads.setdefault(key, head) == head
                        rows[f"{key}/{label}"] = [opening, catch, events]
    return dict(roster=roster, heads=heads, panels=panels, rows=rows, approach=approach)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = run(2)
    assert data == run(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(data["rows"]), "native shots and controls match at both widths.")

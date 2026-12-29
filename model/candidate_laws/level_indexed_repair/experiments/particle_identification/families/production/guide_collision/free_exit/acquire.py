"""Release one qualified incident grant on the freely running guide."""

import ctypes as ct
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
GUIDE, BASE = PARENT["GUIDE"], PARENT["BASE"]
REF = run_path(str(HERE.parent / "read.py"))
Settlement, View, FIELDS, native = (
    BASE[k] for k in ("Settlement", "View", "FIELDS", "native")
)


def assay(bank, u):
    fork = BASE["reserve"](bank, {u: 2})
    v = View(*(getattr(fork, k).ctypes.data for k in FIELDS))
    a = np.array([u], dtype=np.int32)
    out = []
    for n in range(3):
        if n:
            BASE["advance_reserved"](fork, {u: 1}, limit=0)
        before = fork.credit + fork.debit
        status = native().mounted(
            ct.byref(v), bank.a.sink, bank.a.bea, fork.front.shape[1], a.ctypes.data, 1
        )
        moved = np.flatnonzero(fork.credit + fork.debit - before)
        out.append([status, [[int(i), int(fork.words(i)[-1])] for i in moved]])
        if status == 0:
            return out
        assert status == 8 and not len(moved)
    raise ValueError("Unpriced receiver")


def acquire(level):
    def load(path):
        with gzip.open(path) as f:
            return json.load(f)

    guide = load(GUIDE / f"level{level}.json.gz")
    data = load(HERE.parent / f"level{level}.json.gz")
    case = data["settings"]["4/4"]
    sites = guide["sites"]
    mesh = BASE["prepare"](level, placement=1)
    active = set(range(31)) | {guide["sides"][i][0] for i in (11, 19)}
    arms = [
        set(range(15)) | {guide["sides"][11][0]},
        set(range(16, 31)) | {guide["sides"][19][0]},
    ]
    hands = guide["hands"].copy()
    qualified = hands.copy()
    paths = [None, None]
    for n, idx in enumerate(case["shots"]):
        start = hands.copy()
        paid, _ = REF["decode"](
            idx, data["records"], guide["chart"], hands, active, [11, 19], 0
        )
        for i, t in enumerate(case["pilots"]):
            if n == t:
                for u in arms[i]:
                    qualified[u] = start[u]
                paths[i] = paid[i]
        if all(paths):
            break
    prepared = np.zeros_like(mesh.stock)
    prepared[[sites[u] for u in active]] = 1
    fund = prepared.copy()
    initial = np.zeros_like(mesh.hand)
    initial[sites] = qualified
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    cases = {}
    chart = {}
    for i, src in enumerate((11, 19)):
        assert paths[i][-1] == 15
        for side in range(3):
            initial[sites[15]] = side
            fund[:] = prepared
            blank = Settlement(
                replace(mesh, stock=fund.copy(), hand=initial.copy())
            ).advance()
            fund[sites[src]] += 1
            b = Settlement(
                replace(mesh, stock=fund.copy(), hand=initial.copy())
            ).advance()
            assert b.settled and not b.stock[mesh.sink]
            written = np.flatnonzero(b.credit + b.debit)
            books = [[int(u), b.words(u).tobytes().hex()] for u in written]
            (dest,) = [
                int(u) for u in written if int(u) not in {sites[j] for j in active}
            ]
            obs = assay(b, dest)
            shadow = assay(blank, dest)
            for u in {int(u) for u in written} | {
                u for _, x in obs + shadow for u, _ in x
            }:
                chart[u] = [
                    list(map(int, mesh.near[u])),
                    list(map(int, mesh.priority[u])),
                ]
            cases[f"{i}/{side}"] = dict(
                books=books, receiver=dest, purchase=obs, blank=shadow
            )
    return dict(
        center=sites[15],
        sources=[sites[11], sites[19]],
        prefixes=[[sites[u] for u in path] for path in paths],
        cases=cases,
        chart=chart,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = {str(n): acquire(n) for n in (3, 202)}
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Recovered 12 free flights and their 24 terminal auctions.")

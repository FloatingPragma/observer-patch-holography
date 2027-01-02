"""Repeat the free releases. Only mounted copies are offered purchases."""

from copy import deepcopy
import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[1]
R = run_path(str(LAB / "passive_run.py"))
P = run_path(str(LAB / "passive.py"))
K = R["LAB"]["PRICE"]["K"]
FILE = HERE / "turns.json.gz"
U, C, X, V, D, PAYER = 65180, 65183, 65176, 65166, 65178, 65157
BUYERS = (X, C, D, V)


def buy(parent, nodes, k, old=False, bonus=False):
    bank = deepcopy(parent)
    view = K["View"](*(getattr(bank, f).ctypes.data for f in K["FIELDS"]))
    mounted = K["native"]().mounted

    def act(*operations):
        req = np.asarray(operations, dtype=np.int32)
        return mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            req.ctypes.data,
            len(req),
        )

    if bonus:
        assert act(-nodes[V] - 1, 1) == 0

    def run():
        before = bank.credit + bank.debit
        if old:
            count = max(0, 3 * k + 1 - int(bank.debit[nodes[C]]))
            order = (X, D, D) + (C,) * count + (X, X, D)
        else:
            order = tuple(w for w in BUYERS for _ in range(3))
        bids = []
        for w in order:
            n = nodes[w]
            status = act(n)
            if status:
                assert status == 8 and act(-n - 1, 1) == 0 and act(n) == 0
            bids.append(int(status == 8))
        after = bank.credit + bank.debit
        books = {
            str(w): bank.words(n)[before[n] :].tobytes().hex()
            for w, n in nodes.items()
            if after[n] != before[n]
        }
        assert sum(len(bytes.fromhex(z)) for z in books.values()) == 2 * len(order)
        return [bids, books]

    first = run()
    return first if old or bonus else (first, run())


def acquire():
    rows = []
    starts = R["openings"]()
    raw = P["load"]()
    for rev in (False, True):
        base, nodes, ring, shifts, sources = R["prepare"](202, rev)
        for priority in (False, True):
            ref = list(P["trials"](raw[f"202/{int(rev)}/{int(priority)}"]))
            for i, (amounts, doors) in enumerate(starts):
                local = [(q + h) % 3 for q, h in zip(doors, shifts, strict=True)]
                start = R["FULL"]["launch"](base, nodes, ring, amounts, local)
                mask = np.zeros_like(start.a.mask)
                mask[sources] = (1, 2, 4, 8)
                table = start.a.priority
                if priority:
                    table = table[:, ::-1].copy()
                bank = type(start)(
                    replace(start.a, mask=mask, priority=table, sources=sources)
                )
                slot = 3 + list(table[nodes[U]]).index(nodes[PAYER])
                sales = []
                for k in (5, 6):
                    while (
                        bank.words(nodes[U]).tobytes().translate(P["STRIP"]).count(slot)
                        < k
                    ):
                        assert not bank.settled
                        bank.advance(limit=1, reverse=rev)
                    prefix = {w: bank.words(n).tobytes() for w, n in nodes.items()}
                    old = buy(bank, nodes, k, old=True)
                    job, repeat = buy(bank, nodes, k)
                    prepaid = buy(bank, nodes, k, bonus=True)
                    assert all(ref[i][w].startswith(word) for w, word in prefix.items())
                    sales.append(
                        [
                            [len(prefix[w]) for w in sorted(nodes)],
                            old,
                            job,
                            repeat,
                            prepaid,
                        ]
                    )
                bank.advance(reverse=rev)
                assert bank.settled
                assert {w: bank.words(n).tobytes() for w, n in nodes.items()} == ref[i]
                rows.append([rev, priority, i, sales])
            print("Native panel", rev, priority, len(ref), flush=True)
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = acquire()
    if sys.argv[1:] == ["--record"]:
        with FILE.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert raw == decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())

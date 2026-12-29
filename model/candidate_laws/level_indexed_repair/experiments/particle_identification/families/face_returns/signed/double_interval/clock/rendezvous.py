"""Send an independent marked pilot to the place of each predicted return."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
S, RING, RIM = (LAB[k] for k in ("S", "RING", "RIM"))
CLOCK, OBSERVER = 32670729, 32670816


def acquire(width):
    collar = set(RING + RIM)
    for _ in range(width):
        collar.update(v for u in tuple(collar) for v in S.chart(u))
    mesh = S.native_map(collar)
    names = [2 * h + lane for h in mesh.names for lane in (0, 1)]
    ids = {u: i for i, u in enumerate(names)}
    rows = {}
    rosters = []
    for priority in (0, 1):
        order = mesh.priority.copy() if priority else np.sort(mesh.near, axis=1)
        order[order == mesh.sink] = -1
        roster = {}
        rosters.append(roster)
        for j, src in enumerate(RING[1:4:2]):
            for arrival, dest in ((1, src), (2, RING[3 + 2 * j])):
                relay = RIM[RING.index(dest)]
                donor = min(set(S.chart(relay)) - {dest})
                assert donor not in RING + RIM
                hand, stock, mask = (
                    np.zeros_like(x) for x in (mesh.hand, mesh.stock, mesh.mask)
                )
                hand[[ids[u] for u in RING]] = LAB["OPENINGS"][0]
                stock[[ids[u] for u in (*RING, donor, relay, CLOCK)]] = 1
                mask[ids[donor]] = 1
                for u, v in ((donor, relay), (relay, dest)):
                    hand[ids[u]] = list(S.chart(u)).index(v)
                cold = S.Settlement(
                    replace(mesh, stock=stock, hand=hand, mask=mask, priority=order)
                ).advance()
                assert cold.settled and not (cold.credit + cold.debit).any()
                c, m = ids[OBSERVER], ids[CLOCK]
                opcode = 3 + list(order[c]).index(m)
                for mode, delay in (
                    ("both", arrival - 1),
                    ("late", arrival),
                    ("pilot", arrival - 1),
                    ("science", None),
                ):
                    budgets = {m: 18}
                    if mode != "pilot":
                        budgets[ids[src]] = 1
                    if mode != "science":
                        budgets[ids[donor]] = 1
                    b = S.reserve(cold, budgets)
                    S.advance_reserved(b, {m: 18}, limit=0)
                    windows = []
                    for gate in range(4):
                        while np.count_nonzero((b.words(c) & 7) == opcode) < gate + 1:
                            assert not b.settled
                            b.advance(limit=1)
                        grants = []
                        if gate == 0 and mode != "pilot":
                            grants.append(ids[src])
                        if gate == delay:
                            grants.append(ids[donor])
                        if grants:
                            S.advance_reserved(b, grants, limit=0)
                        books = {}
                        for i in np.flatnonzero(b.credit + b.debit):
                            u = names[i]
                            roster[str(u)] = [
                                list(S.chart(u)),
                                [names[v] for v in order[i] if v >= 0],
                            ]
                            books[str(u)] = b.words(i).tobytes().hex()
                        windows.append(books)
                    assert not b.remaining
                    rows[f"{priority}/{src}/{arrival}/{mode}"] = windows
    return dict(rows=rows, priorities=rosters)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    d = acquire(8)
    assert d == acquire(10)
    raw = json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "rendezvous.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(p.read_bytes())
    print(
        "Two-contact pilots and both local science arrivals reproduced on both collars."
    )

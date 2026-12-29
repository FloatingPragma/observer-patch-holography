"""Pay the missing outlet after a two-branch release has run to clearance."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TRI = runpy.run_path(str(HERE.parent / "acquire.py"))
S, LAB, PROBE, RING, RIM = (TRI[k] for k in ("S", "LAB", "PROBE", "RING", "RIM"))
NATIVE = TRI["PAIR"]["NATIVE"]


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    source = RING[2]
    sites = RING + RIM
    initial = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        v = RIM[i] if i in (1, 4) else RING[(i + (1 if i in (0, 3) else -1)) % 6]
        initial[ids[u]] = S.chart(u).index(v)
    groups = []
    for reverse in (False, True):
        order = mesh.priority
        if reverse:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        cases, roster = {}, {}
        for h in range(3):
            hand = initial.copy()
            hand[ids[source]] = h
            cold = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=order)
            ).advance()
            assert cold.settled and not NATIVE["counts"](cold).any()
            first = S.reserve(cold, [ids[source]] * 2)
            S.advance_reserved(first, [ids[source]] * 2)
            assert first.settled
            missing = S.chart(source)[(h + 2) % 3]
            cases[h] = {
                "pair": NATIVE["delta"](first, NATIVE["counts"](cold)),
                "triple": PROBE["record"](cold, ids, sites, roster, [source] * 3),
                "late": PROBE["record"](first, ids, sites, roster, [source]),
                "bypass": PROBE["record"](first, ids, sites, roster, [missing]),
                "quiet": PROBE["record"](first, ids, sites, roster, []),
            }
        groups.append(dict(roster=roster, cases=cases))
    return dict(ring=RING, rim=RIM, groups=groups)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    path = HERE / "books.json.gz"
    raw = json.dumps(rows, separators=(",", ":"), sort_keys=True).encode()
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both priorities and every third-pulse control agree on collars 3 and 6.")

"""Install a passive bridge between two actual capture ports and price its output."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
S, LAB, RING, RIM, PROBE = (OLD[k] for k in ("S", "LAB", "RING", "RIM", "PROBE"))
NATIVE = OLD["TRI"]["PAIR"]["NATIVE"]
A, B = RING[3:5]
R, H, P, G, X, W = RIM[2], 33363971, 33360900, RIM[3], 33360898, 33360921
SPARE = 33360908
CHAIN = (R, H, P, G, X, W)
SITES = tuple(sorted(set(RING + RIM + CHAIN + (SPARE,))))
PROGRAMS = {
    "quiet": [()],
    "a": [(A,)],
    "b": [(B, B)],
    "ab": [(A,), (B, B)],
    "ba": [(B, B), (A,)],
    "AB": [(A, A), (B, B)],
    "BA": [(B, B), (A, A)],
    "place": [(R, RIM[4]), (G,)],
}


def acquire(width):
    mesh, ids, original = LAB["apparatus"](width)
    out = []
    for rev in (0, 1):
        priority = mesh.priority.copy() if not rev else np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
        roster = {}
        openings = {}
        for broken in (False, True):
            stock = original.copy()
            for u in (R, P, X, SPARE if broken else H):
                stock[ids[u]] = 1
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in RING]] = OLD["HANDS"]
            for u, v in zip(CHAIN, CHAIN[1:]):
                hand[ids[u]] = S.chart(u).index(v)
            base = S.Settlement(
                replace(mesh, stock=stock, hand=hand, priority=priority)
            ).advance()
            assert base.settled and not np.any(NATIVE["counts"](base))

            def price(bank):
                return PROBE["prices"](bank, ids, SITES, roster, through_cost=True)

            result = {}
            for name, stages in PROGRAMS.items():
                b = base
                cuts = []
                for grants in stages:
                    inputs = [ids[u] for u in grants]
                    b = S.reserve(b, inputs)
                    before = NATIVE["counts"](b)
                    S.advance_reserved(b, inputs)
                    assert b.settled
                    rows = NATIVE["delta"](b, before)
                    assert set(map(int, rows)) <= set(SITES)
                    cuts.append([grants, rows, price(b)])
                result[name] = cuts
            openings["blocked" if broken else "open"] = {
                "cold": price(base),
                "rows": result,
            }
        out.append({"roster": roster, "openings": openings})
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as archive:
            archive.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Passive release and paid panels agree on the two collars and replay the archive."
    )

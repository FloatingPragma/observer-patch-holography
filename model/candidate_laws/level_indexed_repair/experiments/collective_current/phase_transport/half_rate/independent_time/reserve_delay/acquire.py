"""Acquire the resident and empty releases with the reference service kernel."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "passive_run.py"))
BOOKS = run_path(str(HERE.parent / "passive.py"))


def collect():
    amounts, doors = LAB["openings"]()[84]
    original = BOOKS["load"]()
    data = {}
    for level, reverse in ((5, False), (202, False), (202, True)):
        prefix = f"{level}/{int(reverse)}"
        base, nodes, units, shifts, sources = LAB["prepare"](level, reverse)
        _, at = BOOKS["layout"](level, False)
        local = [(k + j) % 3 for k, j in zip(doors, shifts, strict=True)]
        start = LAB["FULL"]["launch"](base, nodes, units, amounts, local)
        a, d = (nodes[at[u]] for u in (1937, 2032))
        assert start.a.stock[d] == 1
        for flip in range(2):
            key = f"{prefix}/{flip}"
            control = next(b for i, b in enumerate(BOOKS["trials"](original[key])) if i == 84)
            for resident in range(2):
                for turn in range(2):
                    stock, hand = start.a.stock.copy(), start.a.hand.copy()
                    stock[d] = resident
                    hand[a] = (hand[a] + turn) % 3
                    mask = start.a.mask.copy()
                    mask.fill(0)
                    mask[sources] = (1, 2, 4, 8)
                    priority = start.a.priority.copy()
                    if flip:
                        priority = priority[:, ::-1].copy()
                    law = type(start)(replace(start.a, stock=stock, hand=hand, mask=mask,
                                              priority=priority, sources=sources))
                    law.advance(reverse=reverse)
                    assert law.settled
                    books = {u: law.words(i).tobytes() for u, i in nodes.items()}
                    if resident and not turn:
                        assert books == control
                    data[f"{key}/{resident}/{turn}"] = {u: w.hex() for u, w in books.items()}
            print(key, "settled", flush=True)
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    raw = collect()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(raw), path.stat().st_size, sha256(raw).hexdigest())

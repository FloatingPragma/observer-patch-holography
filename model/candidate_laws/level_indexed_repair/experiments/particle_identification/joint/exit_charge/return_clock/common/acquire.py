"""Price the eighteen original terminal tasks on dark, uniform and imbalanced inputs."""
from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
RING, RIM, S = (LAB[k] for k in ("RING", "RIM", "sphere"))
CHALLENGE = LAB["RING_LAB"]["ring_lab"]["lab"]
INPUTS = {
    "dark": (), "six": tuple(range(6)), "positive": (0,), "negative": (3,),
    "omit0": (1, 2, 3, 4, 5), "omit3": (0, 1, 2, 4, 5),
}


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    indexed = [ids[v] for v in RIM]
    hand = np.zeros_like(mesh.hand)
    for j, u in enumerate(RING):
        target = RING[(j + (1 if j % 3 < 2 else -1)) % 6]
        hand[ids[u]] = S.chart(u).index(target)
    origin = dict(zip(RING, (int(hand[ids[v]]) for v in RING), strict=True))
    rows = {}
    for side in range(3):
        local = hand.copy()
        local[indexed] = side
        cold = S.Settlement(replace(mesh, stock=stock, hand=local)).advance()
        assert cold.settled and not CHALLENGE["counts"](cold).any()
        for name, places in INPUTS.items():
            grants = [indexed[i] for i in places]
            bank = S.reserve(cold, grants)
            S.advance_reserved(bank, grants)
            assert bank.settled and not CHALLENGE["counts"](bank).any()
            singles = [CHALLENGE["challenge"](bank, ids, v) for v in RIM]
            costs = [len(attempts) - 1 for attempts in singles]
            funding = dict(zip(indexed, costs, strict=True))
            together = S.reserve(bank, funding)
            S.advance_reserved(together, funding, limit=0)
            before = CHALLENGE["counts"](together)
            assert CHALLENGE["mounted"](together, indexed) == 0
            rows[f"{name}/{side}"] = dict(
                grants=[RIM[i] for i in places], singles=singles,
                collective=CHALLENGE["delta"](together, before),
            )
    return dict(ring=RING, rim=RIM, opening=origin, rows=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    rows = acquire(3)
    assert rows == acquire(6)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Six preparations, three detector aims and individual and collective task receipts agree across both collars.")

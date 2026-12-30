"""Release two simultaneous grants on the complete Level 1 sphere."""

from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOLO = HERE.parents[5] / "photon/static_response/mass_support/one_grant"
B = run_path(str(SOLO / "acquire.py"))["BENCH"]
ROOTS = run_path(str(SOLO / "read.py"))["roots"]


def acquire():
    mesh = B["SMALL"]["prepare"](1, placement=1, stock=1)
    with gzip.open(SOLO / "level1.json.gz", "rt") as source:
        sites = json.load(source)["names"][:12]
    chart = {u: [list(map(int, mesh.near[u])),
                 [int(v) for v in mesh.priority[u] if v >= 0]] for u in sites}
    ring = sites[:6]
    stocks = np.zeros_like(mesh.stock)
    stocks[ring] = 1
    hands = np.zeros_like(mesh.hand)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    trials = []
    for h in ROOTS():
        for i, u in enumerate(ring):
            doors = (ring[(i - 1) % 6], ring[(i + 1) % 6], sites[6 + i])
            hands[u] = chart[u][0].index(doors[h[i]])
        frame = []
        for i, j in combinations(range(6), 2):
            stock = stocks.copy()
            stock[[ring[i], ring[j]]] += 1
            book = B["S"].Settlement(replace(mesh, hand=hands.copy(), stock=stock)).advance()
            assert book.settled
            words = {k: book.words(u).tobytes().hex() for k, u in enumerate(sites)}
            assert sum(len(v) // 2 for v in words.values()) == len(book.tape)
            frame.append({k: v for k, v in words.items() if v})
        trials.append(frame)
    return dict(sites=sites, chart=chart, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record can create a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "level1.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as sink:
            sink.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified 4,800 complete Level 1 simultaneous releases.")

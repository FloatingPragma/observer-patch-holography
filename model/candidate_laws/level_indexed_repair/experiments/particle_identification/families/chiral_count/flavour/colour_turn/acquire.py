"""Two successive one-grant releases with all six ring hands retained between them."""

from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SINGLE = HERE.parents[3] / "photon/static_response/mass_support/one_grant"
BASE = run_path(str(SINGLE / "acquire.py"))
BENCH, S, SERVICE = (BASE[k] for k in ("BENCH", "S", "SERVICE"))


def acquire(level, width=4):
    static = BENCH["STATIC"]
    name = "small.json.gz" if level == 1 else "books.json.gz"
    ref = json.loads(gzip.decompress((static / name).read_bytes()))
    if level == 1:
        mesh = BENCH["SMALL"]["prepare"](1, placement=1, stock=1)
        ids = {u: u for u in range(mesh.sink)}
    else:
        mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    original = json.loads(
        gzip.decompress((SINGLE / f"level{level}.json.gz").read_bytes())
    )
    names = ref["sites"][:12]
    assert names == original["names"][:12]
    local = [ids[u] for u in names]
    ring, catch = local[:6], local[6:]
    chart = original["chart"][:12]
    shift = [chart[j][0].index((j - 1) % 6) for j in range(6)]
    for i in range(6):
        assert all(mesh.near[ring[i]][k] == local[v] for k, v in enumerate(chart[i][0]))
    stock = np.zeros_like(mesh.stock)
    stock[[ids[u] for u in ref["sites"]]] = 1
    hands = np.zeros_like(mesh.hand)
    hands[local] = ref["initial"]
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    roots = run_path(str(SINGLE / "read.py"))["roots"]()
    catalog, indexes, trials = [], {}, []

    def store_cut(bank):
        # Record the actual accumulated words, including those of the first release.
        pages = tuple(bank.words(u).tobytes().hex() for u in local)
        assert sum(map(len, pages)) == 2 * int((bank.credit + bank.debit).sum())
        if pages not in indexes:
            indexes[pages] = len(catalog)
            catalog.append(pages)
        return indexes[pages]

    for tree in roots:
        hands[ring] = [(a + b) % 3 for a, b in zip(tree, shift, strict=True)]
        cold = S.Settlement(replace(mesh, hand=hands.copy())).advance()
        assert cold.settled and not (cold.credit + cold.debit).any()
        row = []
        for a, b in combinations(range(6), 2):
            orders = []
            for sequence in ((a, b), (b, a)):
                bank = S.reserve(cold, [ring[a], ring[b]])
                cuts = []
                for k, site in enumerate(sequence, 1):
                    assert sum(bank.credit[u] for u in catch) == k - 1
                    S.advance_reserved(bank, [ring[site]], limit=0)
                    while True:
                        active = [u for u in ring if bank.stock[u] > 1]
                        if not active:
                            break
                        assert (
                            len(active) == 1 and SERVICE["mounted"](bank, active) == 0
                        )
                    assert sum(bank.credit[u] for u in catch) == k
                    assert not any(bank.debit[u] for u in catch)
                    cuts.append(store_cut(bank))
                assert not bank.remaining
                orders.append(cuts)
            row.append(orders)
        trials.append(row)
    return dict(names=names, chart=chart, books=catalog, trials=trials)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for level in (1, 202):
        result = acquire(level)
        if level == 202:
            assert result == acquire(level, 6)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        dest = HERE / f"orders{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(dest.read_bytes())
        print(
            f"Level {level} acquired 9,600 consecutive two-grant exposures.", flush=True
        )

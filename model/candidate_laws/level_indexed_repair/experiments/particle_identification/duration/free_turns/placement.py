"""Exhaust the registered exterior direction changes with ordinary placement two."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "exchange.py"))


def collect():
    records = {}
    a = LAB["LAB"]["prepare"](0, placement=2, seed=267, stock=1)
    assert a.fallback_collector == 19 and a.sources == [10, 2, 26, 8, 16]
    a.hand[[0, 11]] = 0
    a.stock[[0, 11]] = 3
    initial = a.hand.copy()
    exterior = [u for u in range(a.sink) if a.active[u] and u not in (0, 11)]
    for width in range(3):
        for sites in combinations(exterior, width):
            for d in product((1, 2), repeat=width):
                a.hand[:] = initial
                for u, step in zip(sites, d, strict=True):
                    a.hand[u] = (initial[u]+step) % 3
                key = ",".join(f"{u}/{a.hand[u]}" for u in sites) or "original"
                data = LAB["capture"](a, False)
                assert data == LAB["capture"](a, True)
                records[key] = data
    assert len(records) == 2593
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "placement.json.gz"
    data = collect()
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(path.stat().st_size, sha256(path.read_bytes()).hexdigest())

"""Ordinary full settlements after one or two local withdrawals at opening."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))
BOOKS = runpy.run_path(str(HERE / "read.py"))


def collect(key):
    base = BOOKS["load"](key)
    a = LAB["prepare"](**base["options"])
    origin = base["origin"]
    graph = {int(i): a.near[i].tolist() for i in np.flatnonzero(a.active)}
    dist = LAB["mount"]["distances"](graph, origin, 15)
    assert all(v in graph for u in dist for v in graph[u])
    assert all(graph[u] == base["books"][str(u)][0] for u in graph)
    near = sorted(u for u, d in dist.items() if d <= 9)
    sites = sorted(u for u, d in dist.items() if d in (0, 2))
    assert len(sites) == 7
    mask = np.zeros_like(a.mask)
    beacons = base["beacons"]
    mask[beacons] = [1, 2, 4]
    menu = [[]]+[[u] for u in sites]+[list(p) for p in combinations_with_replacement(sites, 2)]
    rows = []
    for reserve in (False, True):
        for inputs in menu:
            stock = a.stock.copy()
            if not reserve:
                stock[1::2] = a.active[1::2]
            for u in inputs:
                stock[u] -= 1
            opening = replace(a, sources=beacons, mask=mask, stock=stock)
            bank = LAB["Settlement"](opening).advance()
            signature = bank.fingerprint()
            assert bank.settled
            reverse = LAB["Settlement"](opening).advance(reverse=True)
            assert reverse.settled and signature == reverse.fingerprint()
            words = [bank.words(u)[:72].tobytes().hex() for u in near]
            rows.append([reserve, inputs, signature, words])
            del bank, reverse
        print("Read", key, "reserve", reserve, flush=True)
    return dict(law=LAB["VERSION"], options=base["options"], origin=origin,
                beacons=beacons, near=near, sites=sites, rows=rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "202"):
        result = collect(key)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"motion-{key}.json.gz"
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(target.read_bytes())
        print(key, sha256(raw).hexdigest(), target.stat().st_size, flush=True)

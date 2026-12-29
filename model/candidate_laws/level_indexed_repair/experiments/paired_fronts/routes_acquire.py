"""Use native settlements to check one opening in each early-arrival class."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
A = runpy.run_path(str(HERE / "acquire.py"))
R = runpy.run_path(str(HERE / "routes.py"))


def trace(bank, source, near, order, horizon):
    """Match the paid prefix using local notebooks, even after a return."""
    sites = {}
    cursor = {}
    u = source
    pairs = []
    for _ in range(horizon):
        if u not in sites:
            sites[u] = bank.words(u)
            cursor[u] = 0
        if not len(sites[u][cursor[u]:]):
            break
        issue = int(sites[u][cursor[u]])
        cursor[u] += 1
        assert issue in range(3)
        v = near[u][issue]
        if v not in near:
            pairs.append([issue, None])
            break
        if v not in sites:
            sites[v] = bank.words(v)
            cursor[v] = 0
        receipt = int(sites[v][cursor[v]])
        cursor[v] += 1
        assert receipt in range(3, 6) and order[v][receipt-3] == u
        pairs.append([issue, receipt])
        u = v
    return pairs


def collect(key):
    near, order, readings = R["setup"](key)
    base = A["prepare"](level=int(key), placement=1, seed=1843, stock=1)
    assert set(near) == set(np.flatnonzero(base.active))
    for u in near:
        assert near[u] == base.near[u].tolist() and order[u] == base.priority[u].tolist()

    def shoot(path, stops, length, control):
        hand = base.hand.copy()
        for u, v in zip(path, path[1:]):
            hand[u] = near[u].index(v)
        stock = base.stock.copy()
        stock[path[0]] += 1
        shot = replace(base, hand=hand, stock=stock, sources=[], mask=np.zeros_like(base.mask))
        bank = A["Settlement"](shot).advance()
        assert bank.settled
        fingerprint = bank.fingerprint()
        paid = trace(bank, path[0], near, order, length)
        totals = [int(bank.credit[u]) for u in stops]
        if not control:
            assert len(paid) == length and totals[stops.index(path[-1])] >= 1
        del bank
        other = A["Settlement"](shot).advance(reverse=True)
        assert other.settled and fingerprint == other.fingerprint()
        return [paid, totals, fingerprint]

    results = []
    for source, stops, paths in readings:
        length = len(paths[0][0])-1
        grants = [shoot(path, stops, length, False) for group in paths for path in group]
        missed = set(near[source])-{path[1] for group in paths for path in group}
        assert missed
        controls = [shoot([source, u], stops, length, True) for u in sorted(missed)]
        results.append([source, stops, grants, controls])
        print(key, source, length, len(grants), len(controls), flush=True)
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "202"):
        target = HERE / f"routes-{key}.json.gz"
        raw = json.dumps(collect(key), separators=(",", ":")).encode()
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(sha256(raw).hexdigest(), target.stat().st_size, flush=True)

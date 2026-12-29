"""Set every shell hand before launch without specifying any detectors."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "routes_acquire.py"))
A = LAB["A"]


def collect(key):
    data = LAB["R"]["M"]["load"](key)
    source = data["origin"]
    near, order = LAB["R"]["roster"](data)
    graph = {u: [v for v in ns if v in near] for u, ns in near.items()}
    distance = A["mount"]["distances"](graph, source, 7)
    indices = np.array(list(distance))
    shells = np.array(list(distance.values()))
    base = A["prepare"](level=int(key), placement=1, seed=1843, stock=1)
    stock = base.stock.copy()
    stock[source] += 1
    mask = np.zeros_like(base.mask)
    fingerprints = sha256()
    trials = []
    for digits in product(range(3), repeat=8):
        hand = base.hand.copy()
        hand[indices] = np.array(digits, dtype=np.int32)[shells]
        shot = replace(base, hand=hand, stock=stock, sources=[], mask=mask)
        bank = A["Settlement"](shot).advance()
        assert bank.settled
        fingerprint = bank.fingerprint()
        paid = LAB["trace"](bank, source, near, order, 8)
        fingerprints.update(bytes.fromhex(fingerprint))
        del bank
        other = A["Settlement"](shot).advance(reverse=True)
        assert other.settled and fingerprint == other.fingerprint()
        del other
        trials.append(paid)
    return dict(source=source, tickets=trials, settlements=fingerprints.hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "202"):
        target = HERE / f"shells-{key}.json.gz"
        raw = json.dumps(collect(key), separators=(",", ":"), sort_keys=True).encode()
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(key, sha256(raw).hexdigest(), target.stat().st_size, flush=True)

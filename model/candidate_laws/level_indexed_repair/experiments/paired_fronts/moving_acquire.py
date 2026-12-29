"""Acquire the reference lights and direct two-point fronts for MOVING_PLAN.md."""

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


def sample(key):
    level, origin, reverse, stock = A["CASES"][key]
    options = dict(level=level, seed=1843, placement=1, reverse_priority=reverse, stock=stock)
    opening = A["prepare"](**options)
    graph = {int(i): opening.near[i].tolist() for i in np.flatnonzero(opening.active)}
    panel, beacons = A["mount"]["choose"](graph, origin, radius=4)
    assert len(panel) == 61 and len(set(panel+beacons)) == 64

    def expose(sources):
        mask = np.zeros_like(opening.mask)
        for k, u in enumerate(sources):
            mask[u] = 1 << k
        shot = replace(opening, sources=sources, mask=mask)
        bank = A["Settlement"](shot).advance()
        assert bank.settled
        fingerprint = bank.fingerprint()
        other = A["Settlement"](shot).advance(reverse=True)
        assert other.settled and other.fingerprint() == fingerprint
        return bank, fingerprint

    reference, fingerprint = expose(beacons)
    skeleton = reference.tape & 7
    books = {u: [graph[u], opening.priority[u].tolist(), reference.words(u)[:120].tobytes().hex()]
             for u in graph}
    del reference
    trials = []
    for i in range(0, len(panel), 5):
        sources = panel[i:i+5]
        bank, signature = expose(sources)
        assert np.array_equal(bank.tape & 7, skeleton)
        trials.append([sources, signature, [bank.words(u)[:60].tobytes().hex() for u in panel]])
        del bank
    return dict(law=A["VERSION"], options=options, origin=origin, panel=panel, beacons=beacons,
                names=[opening.address(u) for u in panel+beacons], baseline=fingerprint,
                contacts=len(skeleton), books=books, exposures=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    for key in ("3", "reverse", "thin", "202"):
        result = sample(key)
        raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"moving-{key}.json.gz"
        if args.record:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(key, result["beacons"], result["contacts"], sha256(raw).hexdigest(),
              target.stat().st_size, flush=True)

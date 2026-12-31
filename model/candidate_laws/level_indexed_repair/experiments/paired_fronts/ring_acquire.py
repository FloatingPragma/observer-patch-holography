"""One Level 4 settlement for the enrolled static clock test. Verify by a second traversal."""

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


def record():
    options = dict(level=4, placement=1, seed=60919, stock=4, reverse_priority=False)
    initial = A["prepare"](**options)
    graph = {int(i): initial.near[i].tolist() for i in np.flatnonzero(initial.active)}
    panel, beacons = A["mount"]["choose"](graph, 612, radius=4)
    assert len(panel) == 61 and beacons == [76, 948, 1572]
    mask = np.zeros_like(initial.mask)
    for k, u in enumerate(beacons):
        mask[u] = 1 << k
    opening = replace(initial, sources=beacons, mask=mask)
    bank = A["Settlement"](opening).advance()
    assert bank.settled and A["VERSION"] == "level_indexed_repair/0.1"
    fingerprint = bank.fingerprint()
    books = {u: [near, opening.priority[u].tolist(), bank.words(u)[:120].tobytes().hex()]
             for u, near in graph.items()}
    contacts = len(bank.tape)
    del bank
    other = A["Settlement"](opening).advance(reverse=True)
    assert other.settled and other.fingerprint() == fingerprint
    return dict(law=A["VERSION"], options=options, origin=612, panel=panel, beacons=beacons,
                baseline=fingerprint, contacts=contacts, books=books)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = record()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "ring-4.json.gz"
    if args.record:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(data["baseline"], data["contacts"], sha256(file.read_bytes()).hexdigest())

"""Check the two collisions forecast before acquisition on both full-202 collars."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native import SITES, STOP, measure, opening  # noqa: E402

LEFT = (32674404, 32674418)
RIGHT = 33360898


def run(width):
    ready, ids, _ = opening(width, True, 0)
    roster = {}
    shots = {}
    for u in LEFT:
        bank, flight = measure(ready, ids, [u, RIGHT], roster)
        bank, task = measure(bank, ids, list(STOP), roster)
        _, probe = measure(bank, ids, sorted(SITES), roster)
        shots[str(u)] = dict(flight=flight, task=task, probe=probe)
    return dict(shots=shots, roster=roster)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    data = run(5)
    assert data == run(8)
    blob = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "priority.json.gz"
    if opts.record and not path.exists():
        path.write_bytes(gzip.compress(blob, mtime=0))
    assert gzip.decompress(path.read_bytes()) == blob
    print("Two reversed-priority controls agree on both collars.")

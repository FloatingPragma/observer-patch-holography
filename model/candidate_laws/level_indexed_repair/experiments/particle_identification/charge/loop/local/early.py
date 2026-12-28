"""Shift a single grant in the 85-station query. Preserve the released inputs."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native import SITES, STOP, LEFT, RIGHT, measure, opening  # noqa: E402

FIRST = 32674305


def acquire(width):
    cases = {}
    roster = {}
    ready, ids, _ = opening(width, False, 0)
    for a, b in list(product((p[0] for p in LEFT), (q[0] for q in RIGHT))) + [
        (32674404, 33360898),
        (32674418, 33360898),
    ]:
        bank, flight = measure(ready, ids, [a, b], roster)
        bank, task = measure(bank, ids, list(STOP), roster)
        bank, early = measure(bank, ids, [FIRST], roster)
        _, rest = measure(bank, ids, sorted(SITES - {FIRST}), roster)
        cases[f"{a}/{b}"] = dict(flight=flight, task=task, early=early, rest=rest)
    return dict(roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    sample = acquire(5)
    assert sample == acquire(8)
    raw = json.dumps(sample, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "early.json.gz"
    if opts.record:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print("Eleven two-source trials matched on both collars")

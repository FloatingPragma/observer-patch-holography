"""Run one holdout for every combination of the four designated doors."""

from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "robust_runs.py"))
NATIVE = LAB["LAB"]["NATIVE"]
FILE = HERE / "intakes.json.xz"


def capture():
    assert NATIVE["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    trials = []
    for i, doors in enumerate(product(range(3), repeat=4)):
        a = NATIVE["LAB"]["prepare"](level=202, seed=32000 + i, stock=1, placement=1)
        assert a.sink == 6452 and all(a.active[list(LAB["PANEL"])])
        a.mask.fill(0)
        a.sources = [3, 5, 23, 8]
        a.mask[a.sources] = [1, 2, 4, 16]
        a.stock[[3, 5, 23]] = 13
        a.hand[[8, 19, 21, 38]] = doors
        rng = np.random.default_rng(42000 + i)
        for h in np.flatnonzero(a.active):
            rng.shuffle(a.priority[h, :np.count_nonzero(a.priority[h] >= 0)])
        trial = NATIVE["settle"](a, LAB["PANEL"])
        trials.append([i, doors, trial])
        if i % 9 == 8:
            print(i + 1, "verified", flush=True)
    return json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    if sys.argv[1:]:
        with FILE.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(FILE.read_bytes()) == raw
    print(FILE.stat().st_size, sha256(FILE.read_bytes()).hexdigest(), sha256(raw).hexdigest())

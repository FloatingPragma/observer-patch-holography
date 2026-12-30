"""Two remote pilot counts with one or two unlabelled incoming transfers."""

from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "robust_runs.py"))
NATIVE = LAB["LAB"]["NATIVE"]
PANEL = LAB["PANEL"] + (34, 36)
FILE = HERE / "balance.json.xz"


def prepare(seed, stock, left, right, changed):
    a = NATIVE["LAB"]["prepare"](level=202, seed=seed, stock=1, placement=1,
                                reverse_priority=seed == 31001)
    assert a.sink == 6452 and all(a.active[list(PANEL)])
    a.mask.fill(0)
    a.sources = [3, 5, 23, 8]
    a.mask[a.sources] = [1, 2, 4, 16]
    a.stock[[3, 5, 23]] = 13
    a.stock[8] = stock
    for v in (left, right):
        if v:
            a.stock[v] += 1
    for h, v in ((8, 3 if changed else 21), (19, 8), (21, 8),
                 (38, 61), (34, 19), (36, 21)):
        a.hand[h] = a.near[h].tolist().index(v)
    return a


def capture():
    assert NATIVE["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    result = {}
    for seed in (31000, 31001):
        for stock, left, right in product(range(3), (0, 19, 34), (0, 21, 36)):
            a = prepare(seed, stock, left, right, False)
            result[f"{seed}/{stock}/{left}/{right}"] = NATIVE["settle"](a, PANEL)
        result[f"{seed}/changed"] = NATIVE["settle"](prepare(seed, 0, 0, 0, True), PANEL)
        print(seed, flush=True)
    return json.dumps(result, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    if sys.argv[1:]:
        with FILE.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(FILE.read_bytes()) == raw
    print(FILE.stat().st_size, sha256(FILE.read_bytes()).hexdigest(), sha256(raw).hexdigest())

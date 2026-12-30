"""Settle two fresh reports and two independently provisioned pilot stations."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE / "triple_runs.py"))
TEST = run_path(str(HERE / "pilots.py"))
PANEL = (0, 3, 5, 7, 8, 10, 12, 14, 19, 21, 23, 25, 38, 40)


def prepare(seed, start, arm):
    a = NATIVE["LAB"]["prepare"](level=202, seed=seed, stock=1, placement=1)
    assert a.sink == 6452 and all(a.active[list(PANEL)])
    a.stock[5] = 13
    if arm != "solo":
        a.stock[3] = 13
    if arm != "low":
        a.stock[23] = 13
    a.mask.fill(0)
    a.sources = [3, 5, 23, 8]
    a.mask[5], a.mask[23] = 2, 4
    if arm not in ("no1", "solo"):
        a.mask[3] = 1
    if arm not in ("no16", "solo"):
        a.mask[8] = 16
    for h, v in ((8, start), (23, 40), (19, 34), (21, 36), (38, 61), (40, 63)):
        a.hand[h] = a.near[h].tolist().index(v)
    for h, pilot in TEST["CLOCK"].items():
        third, = [v for v in a.near[h] if v not in (3, pilot)]
        a.priority[h] = [3, pilot, third] if seed == 31000 else [pilot, 3, third]
    return a


def capture():
    assert NATIVE["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    result = {}
    for seed in TEST["SEEDS"]:
        for start in TEST["STARTS"]:
            for arm in TEST["ARMS"]:
                a = prepare(seed, start, arm)
                result[f"{seed}/{start}/{arm}"] = NATIVE["settle"](a, PANEL)
            print(seed, start, flush=True)
    return json.dumps(result, separators=(",", ":"), sort_keys=True).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a missing archive.")
    raw = capture()
    file = TEST["FILE"]
    if sys.argv[1:]:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(file.stat().st_size, sha256(file.read_bytes()).hexdigest(), sha256(raw).hexdigest())

"""Acquire two fresh exchanges per contact with no intervention after opening."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
NATIVE = run_path(str(HERE / "triple_runs.py"))
TEST = run_path(str(HERE / "double.py"))
RING, OUTER = TEST["RING"], TEST["OUTER"]


def prepare(reverse, arm):
    a = NATIVE["LAB"]["prepare"](level=202, seed=31000, stock=1, placement=1)
    assert a.sink == 6452 and all(a.active[list(RING + OUTER)])
    a.stock[list(RING)] = 7
    a.mask.fill(0)
    a.sources = list(TEST["WRITERS"])
    for h, bit in TEST["MARK"].items():
        if arm not in ("blank", str(h)):
            a.mask[h] = bit
    for i, h in enumerate(RING):
        pair = [RING[i - 1], RING[(i + 1) % len(RING)]]
        if reverse:
            pair.reverse()
        if h % 2:
            a.hand[h] = a.near[h].tolist().index(pair[0])
            sender = OUTER[i // 2]
            k = a.near[sender].tolist().index(h)
            a.hand[sender] = (k + (arm == "turned" and sender == 8)) % 3
        else:
            third, = [v for v in a.priority[h] if v not in pair]
            a.priority[h] = pair + [third]
    return a


def capture():
    assert NATIVE["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    result = []
    for reverse in (False, True):
        group = {}
        for arm in TEST["ARMS"]:
            a = prepare(reverse, arm)
            group[arm] = NATIVE["settle"](a, RING + OUTER)
        print(reverse, len(group), flush=True)
        result.append(group)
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

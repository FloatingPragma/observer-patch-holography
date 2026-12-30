"""New preparations without the signal at 8, including late pilot controls."""

from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "balance_runs.py"))
NATIVE = LAB["NATIVE"]
FILE = HERE / "fan.json.xz"


def prepare(seed, start, stock, left, right, late=False):
    a = LAB["prepare"](seed, stock, left, right, False)
    a.mask[8] = 0
    a.sources = [3, 5, 23]
    a.hand[8] = a.near[8].tolist().index(start)
    if seed % 2:
        a.priority[:] = a.priority[:, ::-1].copy()
    if late:
        for h, v in ((0, 5), (10, 23)):
            a.hand[h] = a.near[h].tolist().index(v)
    else:
        a.stock[7] = 4
    return a


def capture():
    assert NATIVE["LAB"]["VERSION"] == "level_indexed_repair/0.1"
    result = {}
    grid = product((3, 19, 21), range(3), (0, 19, 34), (0, 21, 36))
    for seed, (start, stock, left, right) in enumerate(grid, 33000):
        a = prepare(seed, start, stock, left, right)
        key = f"{start}/{stock}/{left}/{right}"
        result[key] = NATIVE["settle"](a, LAB["PANEL"])
        if stock == left == right == 0:
            control = prepare(seed, start, 0, 0, 0, late=True)
            result[f"{start}/late"] = NATIVE["settle"](control, LAB["PANEL"])
        if seed % 9 == 2:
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

"""Direct first returns at new stations. No calibration from their answers."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "three.py"))
LAYOUT = (
    ((0, 7, 2, 133, 134, 129), ((0, 262, 261), (1, 259, 280), (2, 12, 15), (5, 513, 256))),
    ((9, 96, 49, 200, 241, 144), ((0, 11, 26), (1, 98, 121), (2, 51, 60), (4, 243, 252))),
    ((32, 39, 34, 645, 646, 641), ((0, 198, 197), (1, 195, 216), (2, 44, 47), (4, 664, 653))),
)


def acquire():
    mesh, mount = LAB["build"](opposite=True, level=3, layout=LAYOUT, counters=(512, 159))
    offsets = {}
    rows = [(6, 6), (12, 2), (12, 3), (3, 6), (12, 4), (12, 3), (6, 3), (12, 4), (12, 3)]
    for n, limits in enumerate(rows):
        a, b = divmod(n, 3)
        if n == 0:
            series = [(k, w, t) for k in range(5)
                      for w, t in (("BAB", 6), ("BAAAB", 3), ("AAABAB", 4))]
        else:
            series = [(2*i, "BAB", t) for i, t in enumerate(limits)]
        words = {"A"*k + w*i for k, w, t in series for i in range(t+1)}
        offsets[f"{a}{b}"] = {w: LAB["run"](mesh, mount, w, False, (a, b)) for w in sorted(words)}
    return dict(mount=mount, offsets=offsets)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "returns.json.gz"
    if sys.argv[1:] and not file.exists():
        file.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("The Level 3 contacts reproduce all registered trials.")

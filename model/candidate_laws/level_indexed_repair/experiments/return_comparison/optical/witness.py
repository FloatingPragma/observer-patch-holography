"""Relocate the two native credit listeners on copies of the radar trial."""

from concurrent.futures import ProcessPoolExecutor
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
duo = run_path(str(HERE / "duo.py"))
W, B, J, C, X = (duo[k] for k in ("W", "B", "J", "C", "X"))
PAIRS = ((W, B), (W, X), (W, C), (J, B))


def panel(args):
    width, sense = args
    records = json.loads(gzip.decompress((HERE / "duo.json.gz").read_bytes()))
    baseline = records[int(sense > 0)]["trials"]
    reports = {}
    for q, control in product((1, 2), ("both", "miss", "no-marker")):
        key = f"{q}/{q-1}/10/{control}"
        reports[key] = []
        for b, w in product(range(2), repeat=2):
            row = []
            for pair in PAIRS:
                words, front = duo["exposure"](width, sense, q, q-1, 10, control, b, w, pair)
                assert words == baseline[key][2*b+w]
                row.append(front)
            reports[key].append(row)
    print(width, sense, len(reports), flush=True)
    return reports


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with ProcessPoolExecutor(max_workers=4) as pool:
        panels = list(pool.map(panel, [(w, s) for w in (8, 9) for s in (-1, 1)]))
    assert panels[:2] == panels[2:]
    file = HERE / "reports.json.gz"
    if sys.argv[1:] == ["--write"] and not file.exists():
        file.write_bytes(gzip.compress(json.dumps(panels[:2]).encode(), mtime=0))
    assert panels[:2] == json.loads(gzip.decompress(file.read_bytes()))
    print("Both optical collars agree on all native reports.")

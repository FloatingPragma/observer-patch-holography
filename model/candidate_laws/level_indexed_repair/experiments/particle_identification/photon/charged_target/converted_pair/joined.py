"""Calibrate a single signed exit count across the two joined optical targets."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FLUX = run_path(str(HERE / "outlet_flux.py"))
C, T, M, Z = FLUX["ARMS"]["C"]
N, shared, D, W = FLUX["ARMS"]["N"]
assert shared == Z
SITES = (C, N, T, M, Z, D, W)


def take(width):
    menu = {str(u): [u] * 105 for u in SITES}
    for key, hub in (("C", C), ("N", N)):
        menu[key + "3"] = [hub] * 3
        menu[key + "three"] = FLUX["LAB"]["peers"](hub)
    rows = {}
    for case in ("blank", "flight", "last"):
        cut, ids, _, _, _ = FLUX["DRIVE"]["prepare"](width, 1, case, "V-first")
        samples = FLUX["batches"](cut, ids, SITES, SITES * 3, menu)
        rows.update({f"{case}/{k}": row for k, row in samples.items()})
    return {"settings": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "joined.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All 33 joined-aperture funding and turn controls matched on both collars.")

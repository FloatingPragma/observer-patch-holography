"""Release P and both neighbours and calibrate single-source readings in the larger detector."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
JOINED = run_path(str(HERE / "joined.py"))
FLUX = JOINED["FLUX"]
C, N, Z = (JOINED[k] for k in ("C", "N", "Z"))
P, K, J = 32674317, 32674318, 32674328
SITES = (*JOINED["SITES"], P, K, J)


def take(width):
    menu = {str(u): [u] * 84 for u in SITES}
    for key, hub in (("C", C), ("N", N), ("Z", Z), ("P", P), ("K", K), ("J", J)):
        menu[key + "3"] = [hub] * 3
        menu[key + "three"] = [v for v in FLUX["LAB"]["peers"](hub) if v in SITES]
    rows = {}
    for case in ("blank", "flight", "last"):
        bank, ids, _, _, _ = FLUX["DRIVE"]["prepare"](width, 1, case, "V-first")
        samples = FLUX["batches"](bank, ids, SITES, SITES * 3, menu)
        rows.update({f"{case}/{name}": row for name, row in samples.items()})
    return {"settings": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "extended.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("All 66 source and three-door comparisons at both collars match.")

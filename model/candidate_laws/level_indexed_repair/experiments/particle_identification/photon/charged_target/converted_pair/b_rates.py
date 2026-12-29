"""Count every exterior payment after equal funding at B, D or X on the optical catch."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE / "opened_x.py"))
D, B, X, N, R = (OPT[k] for k in ("D", "B", "X", "N", "R"))
T = OPT["DRIVE"]["T"]
CORES = {
    "local": ((B, D, X), 21),
    "line": ((T, B, D, X, R), 144),
    "branch": ((T, B, D, X, R, N), 368),
}


def acquire(width):
    results = {}
    for sense in (-1, 1):
        for case in ("flight", "last", "blank"):
            parked, ids = OPT["flight"](width, sense, case, X, assay=False)
            for name, (core, period) in CORES.items():
                doses = {k: [u] * period for k, u in (("B", B), ("D", D), ("X", X))}
                doses.update(
                    idle=[],
                    threeD=[D] * 3,
                    neighbours=[v for v in OPT["LAB"]["peers"](D) if v in core],
                )
                results[f"{sense}/{case}/{name}"] = OPT["FLUX"]["batches"](
                    parked, ids, core, core * 3, doses
                )
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(3)
    assert data == acquire(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "b_rates.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars agree on all 108 count and local-turn comparisons.")

"""Apply 160's unrestricted 96-grant purchase on the original 1950 preparations."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
SOURCE = R["SOURCE"]
C = run_path(str(SOURCE / "common_clock/acquire.py"))
old = R["load"](SOURCE / "common_clock/clocks.json.gz")


def acquire(width):
    routes, _ = R["L"]["clock_readings"](old)
    data = {}
    for key, bank, loc, _, _ in C["openings"](width):
        if key not in routes:
            continue
        before = C["pages"](bank, loc)
        assert before == old[key]["commands"]
        for t in (0, 2, 5, 8):
            assert C["pulse"](bank, loc, t, True) == old[key]["shots"][str(t)]
        bids = {}
        for u in sorted(set(routes[key])):
            g = {loc[u]: 96}
            trial = C["reserve"](bank, g)
            C["advance"](trial, g)
            assert (
                trial.settled and trial.stock[trial.a.sink] == bank.stock[bank.a.sink]
            )
            bids[u] = R["J"]["difference"](C["pages"](trial, loc), before)
        data[key] = bids
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once.")
    data = acquire(12)
    assert data == acquire(13)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "common.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data), "unrestricted 1950 panels matched on both collars.")

"""Move the single returning exterior branch to either side of the same source."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BENCH = run_path(str(HERE.parents[1] / "acquire.py"))
MOUNTS = {"second": (2,), "fourth": (4,)}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = BENCH["acquire"](4, MOUNTS)
    assert data == BENCH["acquire"](6, MOUNTS)
    archive = HERE / "moved.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All twelve moved-collector source cycles agree on both collars.")

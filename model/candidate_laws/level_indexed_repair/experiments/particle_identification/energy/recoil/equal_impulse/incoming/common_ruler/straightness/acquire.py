"""Add two midpoint deposits to the commissioned coast ruler on the same flight."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent

if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    acquire = run_path(str(HERE.parent / "acquire.py"))["acquire"]
    raw = json.dumps(
        acquire(midpoints_only=True), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two midpoint surveys reproduced on each of six flight apertures.")

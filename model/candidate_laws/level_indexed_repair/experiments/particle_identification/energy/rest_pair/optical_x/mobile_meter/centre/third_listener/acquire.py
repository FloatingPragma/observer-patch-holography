"""Draw all compared stocks after the same seventh-contact arrest."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "read.py"))
CENTRE, CASES = CHECK["CENTRE"], CHECK["CASES"]
ACQUIRE = run_path(str(CENTRE / "continuous.py"))
A = ACQUIRE["A"]

if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for width, sense in ((5, 1), (6, -1)):
        bank, ids, source = A["TRAP"]["mounted"](width, sense, "flight", A["X"])
        data[f"{sense}/{width}"] = {
            name: ACQUIRE["run"](bank, ids, 7, True, extras)
            for name, extras in CASES.items()
        }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw

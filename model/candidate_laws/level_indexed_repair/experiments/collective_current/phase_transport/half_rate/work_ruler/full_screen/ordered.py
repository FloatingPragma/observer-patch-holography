"""Repeat the 4,096-grant comparison with the ordinary ordered repair service."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "collars/journals.py"))

if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    local = {}

    def watch(physical, opening, counts, roster, key):
        local[key] = LAB["collect"](physical, opening, counts, roster, key)

    result = LAB["ACQUIRE"]["exposure"](150, (4096,), collect=watch)
    assert all(case["artificial"] == 0 for case in result["runs"].values())
    raw = json.dumps(local, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "ordered-4096.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw

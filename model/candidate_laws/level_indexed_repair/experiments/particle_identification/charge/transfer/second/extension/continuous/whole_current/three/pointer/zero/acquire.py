"""Reproduce the last hundred guide sites. All later payments are checked against the full guide."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
base = run_path(str(HERE.parents[1] / "acquire.py"))
parts = p["r"]["load"](HERE.parent / "parts.json.gz")


def acquire(width):
    data = base["acquire"](width, p["programs"], p["panel"], tail=100)
    cases = json.loads(json.dumps({k: v["rows"] for k, v in data.items()}))
    for mode, rows in cases.items():
        for key in rows.keys() & parts[mode]["rows"].keys():
            assert rows[key][::2] == parts[mode]["rows"][key][::2]
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("The compensation trials agree for both collars.")

"""Reacquire identical openings and change just the fresh survey."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
parent = run_path(str(HERE.parent / "acquire.py"))
baseline = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def acquire(width, programs):
    cases = json.loads(json.dumps(parent["acquire"](width, programs, p["PATH"])))
    for mode, run in cases.items():
        assert run["launch"] == baseline[mode]["launch"]
        for key, (old, _, probe) in baseline[mode]["rows"].items():
            if key not in programs:
                continue
            assert run["rows"][key][::2] == [old, probe]
    return cases


if __name__ == "__main__":
    parts = "--parts" in sys.argv
    if parts:
        sys.argv.remove("--parts")
    programs = run_path(str(HERE / "parts.py"))["programs"] if parts else p["programs"]
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2, programs)
    assert data == acquire(3, programs)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / ("parts.json.gz" if parts else "books.json.gz")
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Fresh five-worker surveys agree at both collars.",
        len(data) * len(programs),
    )

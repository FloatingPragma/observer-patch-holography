"""Acquire both compact journals of each free payment at two collar widths."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
test = run_path(str(HERE / "program.py"))
base = run_path(str(test["zero"].parents[1] / "acquire.py"))


def acquire(width):
    def probe(after, pay):
        return {home: pay(after, {home: 1})[1] for home in test["homes"]}

    runs = base["acquire"](width, test["programs"], inquiry=probe, tail=100)
    return {mode: run["rows"] for mode, run in runs.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    result = acquire(2)
    assert result == acquire(3)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        sum(len(row[1]) for run in result.values() for row in run.values()),
        "free probes at both widths",
    )

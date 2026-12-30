"""Archive fresh ordinary paid words at two collar widths."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
base = run_path(str(HERE.parents[2] / "acquire.py"))
X = p["parent"]["r"]["past"]["X"]


def acquire(width):
    def probe(after, pay):
        return pay(after, {X: 1})[1]

    trials = base["acquire"](width, p["programs"], inquiry=probe, tail=100)
    return {mode: value["rows"] for mode, value in trials.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    trials = acquire(2)
    assert trials == acquire(3)
    raw = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Two collar widths agree on all 160 preparations.")

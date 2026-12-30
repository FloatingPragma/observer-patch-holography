"""Repeat the ordinary local release on the same seven opening preparations."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
base = run_path(str(HERE.parents[2] / "acquire.py"))
previous = p["parent"]["r"]["load"](HERE / "books.json.gz")
targets = ("B", "U", "D", "W", "T", "TT", "LR")
programs = {k: p["programs"]["0/" + k] for k in targets}
X = p["parent"]["r"]["past"]["X"]


def acquire(width, tail):
    def series(bank, pay):
        sequence = []
        for _ in range(97):
            bank, log = pay(bank, {X: 1})
            sequence.append(log)
        return sequence

    runs = base["acquire"](width, programs, inquiry=series, tail=tail)
    data = {}
    for mode, run in runs.items():
        data[mode] = {}
        for k, (prior, seq) in run["rows"].items():
            assert json.loads(json.dumps([prior, seq[0]])) == previous[mode]["0/" + k]
            data[mode][k] = seq
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2, 100)
    assert data == acquire(3, 12)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "repeats.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("2,716 repeated inquiries agree at two collar widths.")

"""Probe every composite preparation on its live surroundings without touching the five workers."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
acq = run_path(str(HERE.parent / "acquire.py"))
programs = run_path(str(HERE / "parts.py"))["programs"]
previous = json.loads(gzip.decompress((HERE / "parts.json.gz").read_bytes()))


def acquire(width):
    def probe(base, pay):
        steps = []
        for _ in range(13):
            base, books = pay(base, {32674325: 1})
            steps.append(books)
        return steps

    cases = json.loads(json.dumps(acq["acquire"](width, programs, inquiry=probe)))
    for mode, run in cases.items():
        assert run["launch"] == previous[mode]["launch"]
        for name, (old, steps) in run["rows"].items():
            assert old == previous[mode]["rows"][name][0]
            assert len(steps) == 13
    return {
        mode: {k: row[1] for k, row in run["rows"].items()}
        for mode, run in cases.items()
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "exterior.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("1,300 matched exterior inquiries at both widths.")

"""Settle two irregular source words, controls and all inlet permutations."""

import gzip
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
COLD = LAB["COLD"]
WORDS = {
    "a": (3, 4, 7, 9, 16, 20, 21, 26, 32, 34, 41),
    "b": (3, 10, 12, 18, 23, 24, 28, 35, 37, 40, 41),
}


def sample(word, order, width, reverse):
    drives = dict.fromkeys(sorted(COLD["SINGLE"] | COLD["MULTI"]), 320)
    return LAB["RIG"]["trial"](
        48, width, reverse, dense=False, report_selection=word,
        extra_drives=drives if order else None,
        inlet_orders=dict.fromkeys(COLD["enrolled"](), order) if order else None,
    )


def capture(record):
    rows = {}
    for case, word in WORDS.items():
        rows[case] = {}
        for order in ((), *permutations(range(3))):
            key = "".join(map(str, order)) or "off"
            books = sample(word, order, 2, False)
            assert books == sample(word, order, 3, True)
            rows[case][key] = books
            print(case, key, len(books), flush=True)
    file = HERE / "rhythm.json.gz"
    if record:
        data = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
        with file.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert json.loads(gzip.decompress(file.read_bytes())) == rows
    print(sha256(file.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first capture.")
    capture(bool(sys.argv[1:]))

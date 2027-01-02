"""Extra native cross-check for the one uncovered probe. Retrospective."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "frequency/acquire.py"))
A, LAB = F["A"], F["LAB"]


def acquire():
    records = []
    for flip in (False, True):
        opening = LAB["prepare"](
            0, placement=1, seed=1744, stock=4, reverse_priority=flip
        )
        lab = LAB["Settlement"](opening).advance()
        job = ([8, 23], 240, 240)
        panel, reports = F["trial"](lab, job, flip, True)
        assert F["trial"](lab, job, flip, False)[0] == panel
        records.append((flip, A["since"](lab, [0] * 38), [(job, panel, reports)]))
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = acquire()
    path = HERE / "extra.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("Both priorities and traversals agree with the archive.")

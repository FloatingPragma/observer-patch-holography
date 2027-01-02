"""Reacquire all signed payments to clearance, including the late control."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "fund.py"))
LAB, A = F["LAB"], F["A"]


def acquire():
    rows = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cases = []
        for bid in ((), (302,), (308,), (310,), (317,)):

            def run(reverse):
                return F["trial"](
                    base, 864, (), bid, flip, reverse, total=1728, finish=True
                )

            data = run(False)
            assert data == run(True)
            cases.append([bid, data])
        rows.append([flip, A["since"](base, [0] * 38), cases])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    path = HERE / "books.json.gz"
    raw = acquire()
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("Five timings, both priorities, both traversals.")

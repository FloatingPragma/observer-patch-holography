"""Compare the native forecast and the first shorter-prefix rival."""

from pathlib import Path
from runpy import run_path
from gzip import compress, decompress
from hashlib import sha256
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = A["LAB"]
STARTS = ((), (34,), (37,), (33, 37), (37, 33), (34, 37), (37, 34), (23, 34), (34, 23))
PLAN = "3c8dba5dd6ddfe5d10aa627dabe21c89cf08c780eff1b42c07965fc0d7b4d55a"


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    data = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        cases = []
        for n in (288, 450):
            for p in STARTS:
                job = list(p), n, 288
                record, reports = A["trial"](base, job, flip, True)
                assert record == A["trial"](base, job, flip, False)[0]
                cases.append([job, record, reports])
        data.append([flip, A["A"]["since"](base, [0] * 38), cases])
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run python3 -IB acquire.py [--record]")
    path = HERE / "books.json.gz"
    raw = acquire()
    print(sha256(raw).hexdigest())
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())

"""Run the frozen arrival panel on the same settlement and two local releases."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
LIB = LAB["LIB"]
PLAN = "32bce1d6aa09b17f54167db7f17ccec2ee6427fec9783442e3903faf8b5cf05b"


def panel():
    for prep in ("", "A", "B"):
        yield 96, 2, prep, [0, 0]
        for j in range(2):
            for t in range(73, 79):
                cut = [0, 0]
                cut[j] = t
                yield 96, 2, prep, cut


def acquire():
    assert sha256((HERE / "ARRIVAL_PLAN.md").read_bytes()).hexdigest() == PLAN
    results = []
    for flip in (False, True):
        lab = LIB["Settlement"](
            LIB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        runs = []
        for job in panel():
            views = []
            for reverse in (False, True):
                try:
                    views.append(LAB["trial"](lab, 1744, job, reverse))
                except Exception as e:
                    views.append({"failure": str(e)})
            runs.append([job, views[0] if views[0] == views[1] else {"orders": views}])
        results.append([flip, LAB["since"](lab, [0] * 38), runs])
    return json.dumps(results, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    data = acquire()
    path = HERE / "arrivals.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(data, compresslevel=6, mtime=0))
    assert data == decompress(path.read_bytes())
    print(sha256(data).hexdigest(), len(data))
    assert not any(b in data for b in (b"orders", b"failure", b"stalled"))

"""Run a fresh four-pair copy for each possible input and each balanced pole."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "detector.py"))
A = run_path(str(HERE.parent / "acquire.py"))


def acquire():
    a, ids, cells, chart = A["T"]["layout"](5, 1, count=4)
    quiet = A["T"]["A"]["Settlement"](a).advance()
    assert quiet.settled and not quiet.credit.any()
    reader = cells[1]["y"]
    assert reader == 32670820
    sides = (0, 1, 0, 0)
    records = []
    for axis in (0, 1):
        for w in range(512):
            cfg = D["decode"](w, axis)
            b = A["prepare"](quiet, ids, cells, cfg, (0,) * 4)
            shot = A["BASE"]["release"](b, ids, cells, sides, 1)
            assert shot.credit.sum() == 60 and shot.credit[ids[reader]] == 1
            records.append({k: shot.words(ids[int(k)]).tobytes().hex() for k in chart})
    return dict(rows=records, cells=cells, chart=chart, reader=reader)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "outlet.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())

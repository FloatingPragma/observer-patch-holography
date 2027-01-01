"""Test a different grant on indistinguishable early readings."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
DOORS = ("01021201", "01020101")


def collect():
    engine = run_path(str(HERE / "acquire.py"))
    a = engine["A"]
    rows = []
    for pr in (False, True):
        for code in DOORS:
            doors = tuple(map(int, code))
            reports = []
            for tags in ((40, 19), (38, 3)):
                base = a["R"]["A"]["apparatus"](pr)
                reg, idx = a["R"]["SWAP"](base, *tags)
                ids = {u: int(idx[u]) for u in engine["IDS"]}
                args = reg, ids, (21, 38), doors, 19, 1, 48, 0
                direct = engine["run"](*args, False, tags, 1)
                assert direct == engine["run"](*args, True, tags, 1)
                reports.append(direct)
            (at, raw, f, job), (pos, other, g, sale) = reports
            assert (at, raw, job) == (pos, other, sale)
            rows.append([pr, code, at, raw, f, g, job])
    buf = json.dumps(rows, separators=(",", ":")).encode()
    print(len(rows), sha256(buf).hexdigest())
    path = HERE / "contrast.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(buf, mtime=0))
    assert buf == decompress(path.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    collect()

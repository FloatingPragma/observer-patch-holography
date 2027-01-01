"""Test one representative of every initial service size, including saturation."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "bill_native.py"))
S = W["S"]
A = S["A"]
OUT = HERE / "threshold.json.gz"


def collect():
    lab = A["A"]["R"]["SWAP"](A["A"]["R"]["A"]["apparatus"](True), 40, 23)
    for n in (0, 1, 3, 17):
        for total in [*range(15), 24, 65]:
            for a in sorted({0, min(1, total), min(2, total), total}):
                args = (lab, n, a, total - a)
                result = W["trial"](*args, False, 1)
                assert W["trial"](*args, True, 1) == result
                yield result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Pass --record to save.")
    trials = list(collect())
    original = json.dumps([r[:-1] for r in trials], separators=(",", ":")).encode()
    assert original == decompress(OUT.read_bytes())
    raw = json.dumps([r[-1] for r in trials], separators=(",", ":")).encode()
    print(sha256(raw).hexdigest())
    target = HERE / "meter.json.gz"
    if "--record" in sys.argv:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())

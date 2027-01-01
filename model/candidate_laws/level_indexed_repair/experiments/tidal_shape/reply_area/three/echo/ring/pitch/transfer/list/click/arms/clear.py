"""New releases from 729 clean openings. Only 8 and 23 have local grants."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
P = A["P"]
OUT = HERE / "clear.json.gz"


def run():
    pair = (8, 23)
    for pr in (False, True):
        a = A["apparatus"](pr)
        for opening in product(range(3), repeat=6):
            h = a.hand.copy()
            h[A["IDS"][1:7]] = opening
            b = replace(a, hand=h)
            expected, grants = P["simulate"]((), pair, pr, (0, *opening, 1))
            books, log = A["native"](b, (), pair, grants, False)
            assert (books, log) == A["native"](b, (), pair, grants, True)
            assert (
                expected == books
                and P["triggers"](books, pr, pair) == log
                and len(log) == 10
            )
            yield [pr, opening, log, [x.hex() for x in books]]
        print(pr, "729", flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    raw = json.dumps(list(run()), separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(sha256(raw).hexdigest())

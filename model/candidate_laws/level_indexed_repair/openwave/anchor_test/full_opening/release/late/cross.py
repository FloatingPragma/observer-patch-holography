"""Held choices of one unit at two donors, after W's 39th or 40th receipt."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))


def collect():
    trials = []
    for flip in (False, True):
        parent = A["opening"](flip)
        for t, a, b in product((39, 40), (0, 1), (0, 1)):
            if a or b:
                trial = A["trial"](parent, t, a, b)
                assert trial == A["trial"](parent, t, a, b, True)
                trials.append([flip, t, a, b, trial])
    return json.dumps(trials, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent file.")
    raw = collect()
    dest = HERE / "cross.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(dest.read_bytes())
    print("Uncompressed SHA-256", sha256(raw).hexdigest())

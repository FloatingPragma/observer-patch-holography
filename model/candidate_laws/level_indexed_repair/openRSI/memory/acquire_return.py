"""Stop after W's receipt 88 and retain eleven books. No final return."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LATE = HERE.parents[1] / "openwave/anchor_test/full_opening/release/late"
A = run_path(str(LATE / "acquire.py"))


def collect():
    rows = []
    for flip in (False, True):
        parent = A["opening"](flip)
        for t, a, b in product((39, 40), (0, 1), (0, 1)):
            pages = A["trial"](parent, t, a, b, stop=True)
            assert pages == A["trial"](parent, t, a, b, reverse=True, stop=True)
            rows.append([flip, t, a, b, pages])
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent file.")
    raw = collect()
    path = HERE / "stops.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("Uncompressed SHA-256", sha256(raw).hexdigest())

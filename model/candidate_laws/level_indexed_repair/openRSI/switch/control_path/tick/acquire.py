"""Replay a longer four-reader tour on the published apparatus."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FOUR = HERE.parents[3] / "experiments/tidal_shape/reply_area/four"


def main(record):
    measure = run_path(str(FOUR / "acquire.py"))["measure"]
    row = measure(202, [6, 19, 8, 3, 0, 5], 10, 760000, False)
    raw = (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode()
    print("Seven books", len(raw), sha256(raw).hexdigest())
    path = HERE / "books.json.gz"
    if record:
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as g,
        ):
            g.write(raw)
    assert decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Optional --record")
    main(bool(sys.argv[1:]))

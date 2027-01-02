"""An eighteenth advance at F, on the two original openings in both service orders."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BOOK = HERE / "books.json.gz"


def acquire(record=False):
    lab = run_path(str(HERE.parent / "acquire.py"))
    # The parent reader requires equality in both traversals for every acquisition.
    data = lab["acquire"]([18])
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with BOOK.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(BOOK.read_bytes()) == raw
    print("SHA-256 of uncompressed books", sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates the archive once.")
    acquire(bool(sys.argv[1:]))

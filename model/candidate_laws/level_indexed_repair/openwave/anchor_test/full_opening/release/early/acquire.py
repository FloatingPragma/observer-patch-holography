"""Check the date of a single pulse on the twelve identical free words."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "whole" / "acquire.py"))
BIDS = run_path(str(HERE.parent / "whole" / "read.py"))["BIDS"]


def capture():
    words, rows = {}, []
    for flip in (False, True):
        parent = A["Settlement"](
            A["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        ).advance()
        for n in (96, 102):
            for t in range(25, 43):
                if t in (30, 36):
                    continue
                for bid in BIDS:
                    sample = A["trial"](parent, n, bid, t, 3, False)
                    assert sample == A["trial"](parent, n, bid, t, 3, True)
                    prep, released, mark = sample
                    pages = [
                        [words.setdefault(w, len(words)) for w in row]
                        for row in (prep, released)
                    ]
                    rows.append([flip, n, bid, t, 3, mark, *pages])
            print(
                "Reversed",
                flip,
                "each donor",
                n,
                "cumulative programs",
                len(rows),
                flush=True,
            )
    return json.dumps([list(words), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("SHA-256 of uncompressed archive", sha256(raw).hexdigest())

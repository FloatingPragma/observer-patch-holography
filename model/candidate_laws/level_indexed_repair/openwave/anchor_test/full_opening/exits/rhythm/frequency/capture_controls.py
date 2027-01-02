"""Replay the four double-rate distinctions natively, and the three-pulse control."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
L = A["LAB"]


def capture():
    rows = []
    for flip in (False, True):
        lab = L["Settlement"](
            L["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        for names in ((17, 22), (22, 26), (20, 37), (34, 37), (25, 16)):
            for pair in (names, names[::-1]):
                args = list(pair), 240, 240
                books, marks = A["trial"](lab, args, flip, True)
                assert A["trial"](lab, args, flip, False)[0] == books
                rows.append((flip, pair, books, marks))
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = capture()
    path = HERE / "controls.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))

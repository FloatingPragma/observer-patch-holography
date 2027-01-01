"""Continue the third 64-pair bank to pair 80 on two traversals."""

from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
A = run_path(str(HERE.parent / "acquire.py"))
OUT = HERE / "eighty.json.gz"


def acquire():
    old = F["R"]["load"](F["OLD"] / "books.json.gz")["pairs"][F["LONG"]]["train"]
    rows = {}

    def continuation(source, label, reverse):
        if label != F["LONG"]:
            return
        bank = A["pair"](source, (7, 20) * 80, reverse)
        assert bank["opening18"] == old["opening18"]
        assert bank["shots"][:128] == old["shots"]
        assert bank["journal18"].startswith(old["journal18"])
        rows[reverse] = bank["shots"][128:]

    A["acquire"]({}, follow=continuation)
    assert rows[True] == rows[False] and len(rows[True]) == 32
    return json.dumps(rows[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record writes a new archive once.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(OUT.read_bytes()) == raw
    print("Third opening, 128 old and 32 new releases, both service orders.")

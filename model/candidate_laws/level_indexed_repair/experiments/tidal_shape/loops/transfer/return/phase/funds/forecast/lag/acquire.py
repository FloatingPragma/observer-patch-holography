"""Acquire matched new purchases with both receiving orders at 46."""

from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))


def acquire():
    orders = {
        f"{x}-{y}": ((71, 29, 1), (None, 31, x - 7), (None, 50, y - 7))
        for x, y in product((4, 7, 9, 11), repeat=2)
    }
    result = {}
    for direction in ("normal", "reverse"):

        def run(reverse):
            return A["L"]["record"](
                reverse,
                False,
                readers=(46, 31),
                transfers=orders,
                arms=A["ARMS"],
                turn=(46,) if direction == "reverse" else (),
            )

        rows = run(False)
        assert rows == run(True)
        result[direction] = rows
        for a, series in rows.items():
            for label, row in series.items():
                ref = result["normal"][a][label]
                assert row["extra"] == ref["extra"] and row["loss"] == ref["loss"]
                assert row["words"] == {**ref["words"], "46": row["words"]["46"]}
    return json.dumps(result, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes once.")
    raw = acquire()
    p = HERE / "books.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(p.read_bytes()) == raw
    print("32 pairs, both traversals and every signed control agree.")

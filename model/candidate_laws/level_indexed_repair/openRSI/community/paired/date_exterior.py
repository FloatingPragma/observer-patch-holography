"""Date exterior door changes by the number of completed grants at position 1."""

from collections import Counter
from gzip import compress, decompress
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))["A"]


def collect():
    rows = []
    for level in (2, 202):
        opening, ids = A["setup"](level, False, "work")
        outside = [ids[v] for v in (4, 5, 7, 9, 10, 11)]
        bank = A["Settlement"](opening).advance()
        assert bank.settled
        for j, a, b in product(range(14), range(3), range(3)):
            prep = [ids[7]] * j + [ids[4]] * a + [ids[10]] * b
            child = A["reserve"](bank, Counter(prep + [ids[1]] * 865))
            for u in prep:
                A["advance_reserved"](child, [u])
                assert child.settled
            notes = [[] for _ in outside]
            for k in range(865):
                for book, site in zip(notes, outside, strict=True):
                    door = next(int(x) for x in reversed(child.words(site)) if x < 3)
                    if not book or book[-1][1] != door:
                        book.append([k, door])
                A["advance_reserved"](child, [ids[1]])
                assert child.settled
            assert not child.remaining
            rows.append([level, j, a, b, notes])
        print("Levels checked through", level, flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    data = collect()
    path = HERE / "exterior.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(data, mtime=0))
    assert decompress(path.read_bytes()) == data
    print("All exterior records agree.")

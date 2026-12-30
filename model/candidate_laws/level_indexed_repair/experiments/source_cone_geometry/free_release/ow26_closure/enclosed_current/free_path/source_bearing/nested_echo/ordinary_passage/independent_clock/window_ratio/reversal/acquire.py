"""Record all five prospective purchases and their preparations in both service orders."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "acquire.py"))["LAB"]
ARMS = ((145, 6, 83), (145, 7, 83), (145, 8, 83), (110, 0, 52), (110, 1, 52))


def acquire(opening, donor, count, buyer, reverse):
    bank = opening
    books = []
    for home in [donor] * count + [buyer]:
        bank, book = LAB["FLIGHT"]["shot"](bank, home, 1, reverse=reverse)
        assert bank.settled
        books.append(book)
    return books


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    opening = LAB["opening"]()
    cases = {}
    for donor, n, buyer in ARMS:
        books = acquire(opening, donor, n, buyer, False)
        assert books == acquire(opening, donor, n, buyer, True)
        cases[f"{donor}/{n}/{buyer}"] = books
    raw = json.dumps(cases, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both service enumerations reproduce all five final releases and every preparatory grant.")


if __name__ == "__main__":
    main()

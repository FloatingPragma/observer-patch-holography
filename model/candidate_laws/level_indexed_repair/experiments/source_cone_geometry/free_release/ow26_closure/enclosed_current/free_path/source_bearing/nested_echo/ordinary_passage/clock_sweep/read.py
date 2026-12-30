"""Replay common observer-clock tolerances from ordinary signed books."""

import gzip
import json
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PASSAGE = run_path(str(HERE.parent / "read.py"))
ORDER = run_path(str(HERE.parent / "clock_order.py"))["order"]
RATES = run_path(str(HERE / "rates.py"))
STOCK, _, ROSTER, _, _ = PASSAGE["PREP"]["survey"]()


def records(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def observation(record):
    _, _, sent, received = PASSAGE["decode"](record, STOCK, ROSTER)
    books = record["books"]
    return books, ORDER(books, sent, received)


def report(observations):
    rows = set().union(*(RATES["cycles"](books, links) for books, links in observations))
    best = RATES["calendars"](observations)
    print("Cycles", sorted(rows), "strictly feasible door weights", best)
    for k in [Fraction(7,5), Fraction(140,99), Fraction(99,70), Fraction(3,2), Fraction(2), Fraction(3)]:
        print(k, RATES["ratio_bounds"](rows, k))


if __name__ == "__main__":
    report([observation(r) for r in records(HERE.parent / "books.json.gz").values()])

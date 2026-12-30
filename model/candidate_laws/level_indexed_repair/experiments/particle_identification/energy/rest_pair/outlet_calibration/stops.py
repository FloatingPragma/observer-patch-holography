"""Verify or reacquire the two publicly enrolled upstream vacancies."""

import gzip
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "third_read.py"))
R = READ["R"]
STOPS = {32676868: (672, 384), 32676893: (252, 144)}


def read_stops(rows):
    original = R["load"](HERE.parent / "reset.json.gz")
    reference = R["load"](HERE / "books.json.gz")
    assert set(rows) == set(map(str, STOPS))
    held = {}
    for stop, expected in STOPS.items():
        cases = rows[str(stop)]
        assert cases.keys() == reference.keys()
        for setting, trial in cases.items():
            _, counts = READ["check"](
                trial, reference[setting], original[int(setting[0])], stop
            )
            assert (counts[READ["D"]], counts[READ["E"]]) == expected
            assert held.setdefault(stop, counts) == counts
        print(stop, "restored raw D / E counts:", *expected)
    a, b = R["measure"]()
    matching = Counter()
    for size in range(1, len(a) + 1):
        for group in combinations(a, size):
            total = sum(a[u] for u in group)
            if all(
                sum(held[stop][u] for u in group) == rate * total
                for stop, rate in ((32676868, 8), (32676893, 3))
            ):
                matching[F(sum(b[u] for u in group), total)] += 1
    assert sum(matching.values()) == 511 and len(matching) == 314
    assert (matching[F(1, 2)], matching[F(1, 6)], matching[F(1)]) == (1, 7, 0)
    print(
        "Apertures passing all three work standards:",
        sum(matching.values()),
        "with",
        len(matching),
        "distinct readings on B.",
    )


def native():
    acquire = run_path(str(HERE / "third.py"))["acquire"]
    rows = {}
    for stop in STOPS:
        cases = {}
        for priority in (False, True):
            for reverse in (False, True):
                case = acquire(3, priority, reverse, stop)
                assert acquire(5, priority, reverse, stop) == case
                cases[f"{int(priority)}/{int(reverse)}"] = case
        rows[str(stop)] = cases
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit(
            "Enable assertions. --native repeats the acquisition; --record creates a new archive."
        )
    path = HERE / "stops.json.gz"
    if sys.argv[1:]:
        raw = native()
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as handle:
                handle.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    read_stops(R["load"](path))

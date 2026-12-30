"""Acquire settled, unmarked train continuations including the two extra witnesses."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
TEST = run_path(str(HERE / "order.py"))


def acquire(radius, rev, gap, arm, extra=None):
    def collect(bank, ix, roster, reverse, wait):
        from continuation import reserve, advance_reserved
        settled = reserve(bank, {})
        advance_reserved(settled, {}, reverse=bool(reverse))
        assert settled.settled
        names = {i: u for u, i in ix.items() if settled.a.active[i]}

        def contacts(row):
            return [names.get(v) for v in row]

        def record(u):
            i = ix[u]
            book = settled.words(i).tobytes()
            assert not book or max(book) < 6
            return contacts(settled.near[i]), contacts(settled.priority[i]), book

        keep = set(roster).union(TEST["WITNESSES"])
        assert len(keep) == 19 and keep <= set(names.values())
        books = {}
        for u in sorted(keep):
            near, order, word = record(u)
            books[u] = [near, order, word.hex()]
        result = dict(books=books)
        working_window = (radius, gap) in ((52, 2), (60, 6)) or (extra is not None and gap == 6)
        if arm == "three" and working_window:
            full = {u: record(u) for u in names.values()}
            bounds = TEST["projection"](full, extra)
            result["full"] = dict(stations=len(full), entries=sum(len(t[2]) for t in full.values()),
                                  bounds=bounds)
        return result

    design = ("three", gap, 1, radius, rev, "last", arm)
    return LAB["native_trial"](design, "plain", survey=collect, blind=True)["cuts"]


def check(create):
    data = {}
    for radius in (52, 48, 56, 60):
        for rev in (0, 1):
            for gap in ((2, 4) if radius == 52 else (2, 4, 6)):
                for arm in ("three", "first_two", "blank"):
                    key = f"{radius}/{rev}/{gap}/{arm}"
                    data[key] = acquire(radius, rev, gap, arm)
        print(radius, len(data), "settled continuations so far", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if create:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    check(bool(sys.argv[1:]))

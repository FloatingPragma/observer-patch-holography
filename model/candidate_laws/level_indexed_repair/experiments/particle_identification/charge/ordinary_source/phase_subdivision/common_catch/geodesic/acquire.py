"""Ordinary funded preparations and freely clearing single and joint continuations."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
LAB = run_path(str(PARENT / "acquire.py"))["R"]


def run(parent, grants):
    child = LAB["reserve"](parent, grants)
    assert all(parent.stock[u] == 1 for u in grants)
    start_lane = int(parent.progress[0] % 2)
    LAB["advance_reserved"](child, grants)
    assert child.settled and np.array_equal(child.stock[:-1], parent.stock[:-1])
    assert child.stock[-1] == parent.stock[-1] + sum(grants.values())
    assert np.array_equal(child.sent, child.expected[2])
    start = parent.debit + parent.credit
    after = child.debit + child.credit
    books = {}
    for u in np.flatnonzero(after != start):
        books[int(u)] = [
            int(parent.debit[u]),
            int(parent.credit[u]),
            child.words(u)[start[u] :].tobytes().hex(),
        ]
    assert np.all(child.mask[:-1][child.a.active[:-1]] == 31)
    return child, dict(
        start_lane=start_lane,
        end_lane=int(child.progress[0] % 2),
        issues=int(child.debit.sum() - parent.debit.sum()),
        books=books,
    )


def main():
    start = LAB["Settlement"](
        LAB["prepare"](5, placement=1, seed=87491, stock=4)
    ).advance()
    assert start.settled and start.debit.sum() == 83561081
    assert np.array_equal(start.stock[:-1], start.a.active[:-1])
    assert np.all(start.mask[:-1][start.a.active[:-1]] == 31)
    warm, stage = run(start, {466: 6, 467: 10})

    def measure(opening, grants):
        row = run(opening, grants)[1]
        print(grants, row["issues"], flush=True)
        return row

    records = dict(
        prime=stage,
        plus=measure(warm, {466: 1}),
        minus=measure(warm, {467: 1}),
        pair=measure(warm, {466: 1, 467: 1}),
        cold_plus=measure(start, {466: 1}),
        cold_minus=measure(start, {467: 1}),
    )
    del warm
    other, records["first"] = run(start, {5673: 1})
    records["second"] = measure(other, {5673: 1})
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()

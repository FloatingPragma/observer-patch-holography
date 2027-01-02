"""Test a clock report at W and a later choice at 22."""

from dataclasses import replace
from itertools import product
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "whole" / "acquire.py"))
reserve, advance = A["reserve"], A["advance_reserved"]
W = 35


def run(parent, k, t, a, b, c, reverse):
    n = 96 + 6 * k
    bank = reserve(parent, {0: n + a, 1: n + b, 25: 1, 3: 1, W: 3, 22: c})

    def dates():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def pages(old):
        return [bank.words(u)[k:].tobytes().hex() for u, k in enumerate(old)]

    def until(values, limit):
        while values() < limit:
            assert not bank.settled
            advance(bank, limit=1, reverse=reverse)
        assert values() == limit

    before = dates()
    for u in (25, 3):
        advance(bank, [u], reverse=reverse)
        assert bank.settled
    prep, start = pages(before), dates()
    initial = list(map(int, bank.credit[[0, 11, 22, W]]))
    d0 = bank.debit[:2].tolist()
    slot = bank.a.priority[22].tolist().index(W)

    def payments_from_w():
        return bank.words(22)[start[22] :].tobytes().count(251 + slot)

    advance(bank, {0: n, 1: n}, limit=0)
    until(lambda: int(bank.credit[W]), initial[-1] + t + 6 * k)
    probe = dates()
    advance(bank, {W: 3}, limit=0)
    additions = []
    for u, dose in enumerate((a, b)):
        until(lambda: int(bank.debit[u]) - d0[u], 300 + 21 * k)
        additions.append(dates())
        if dose:
            advance(bank, {u: dose}, limit=0)
    # Only worker 22's receipts choose the cut for the last intervention.
    until(payments_from_w, 31 + 2 * k)
    additions.append(dates())
    held = int(bank.known[22, 0])
    advance(bank, {22: 1} if c else (), reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert (
        bank.stock[parent.a.sink] - parent.stock[parent.a.sink] == 2 * n + 5 + a + b + c
    )
    cuts = [[x - y for x, y in zip(z, start, strict=True)] for z in (probe, *additions)]
    marks = []
    if bank.a.bea == W:
        journal = [event for event in bank.journal(W) if event["kind"] == "credit"]
        marks = [event["latestForeignCredit"] for event in journal[initial[-1] :]]
        assert len(marks) == int(bank.credit[W]) - initial[-1]
    return initial, prep, cuts, pages(start), held, marks


def collect():
    index, rows = {}, []
    for flip in (False, True):
        base = A["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        assert base.bea == 11
        old, monitored = [
            A["Settlement"](replace(base, bea=u)).advance() for u in (11, W)
        ]
        for u in range(38):
            assert old.words(u).tobytes() == monitored.words(u).tobytes()
        for args in product((0, 1, 4), (39, 40), (0, 1), (0, 1), (0, 1)):
            sample = run(monitored, *args, False)
            assert sample == run(monitored, *args, True)
            for reverse in (False, True):
                assert sample[:-1] == run(old, *args, reverse)[:-1]
            initial, prep, cuts, words, held, marks = sample
            books = [
                [index.setdefault(w, len(index)) for w in pages]
                for pages in (prep, words)
            ]
            rows.append([flip, *args, initial, cuts, *books, held, marks])
        print("Reversed", flip, "cumulative cases", len(rows), flush=True)
    return json.dumps([list(index), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = collect()
    path = HERE / "front.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print("Uncompressed SHA-256", sha256(raw).hexdigest())

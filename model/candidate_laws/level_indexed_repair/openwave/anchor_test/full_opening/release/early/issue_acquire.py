"""One grant to W after its issue instead of its receipt. Whole 5007."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "whole" / "acquire.py"))
advance, reserve, W = A["advance_reserved"], A["reserve"], 35


def release(parent, tick, reverse):
    bank = reserve(parent, {0: 96, 1: 96, 25: 1, 3: 1, W: 3})

    def cut():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def pages(old):
        return [bank.words(u)[k:].tobytes().hex() for u, k in enumerate(old)]

    before = cut()
    for u in (25, 3):
        advance(bank, [u], reverse=reverse)
        assert bank.settled
    setup = pages(before)
    start = cut()
    target = int(bank.debit[W]) + tick
    advance(bank, {0: 96, 1: 96}, limit=0)
    while bank.debit[W] < target:
        assert not bank.settled
        advance(bank, limit=1, reverse=reverse)
    mark = cut()[W] - start[W]
    assert bank.debit[W] == target and mark == 2 * tick
    advance(bank, {W: 3}, reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert bank.stock[parent.a.sink] - parent.stock[parent.a.sink] == 197
    return [tick, mark, setup, pages(start)]


def capture():
    parent = A["Settlement"](A["prepare"](0, placement=1, seed=5007, stock=4)).advance()
    rows = []
    for tick in range(25, 39):
        sample = release(parent, tick, False)
        assert sample == release(parent, tick, True)
        rows.append(sample)
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent file.")
    raw = capture()
    target = HERE / "issues.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print("Uncompressed SHA-256", sha256(raw).hexdigest())

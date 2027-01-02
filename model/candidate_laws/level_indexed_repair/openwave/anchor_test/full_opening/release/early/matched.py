"""Match the number of free receipts remaining on copies of the six preparations."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement, prepare  # noqa: E402

W = 35


def trial(parent, nm, bid, tick, dose, reverse):
    funding = Counter({0: nm[0], 1: nm[1], W: dose})
    funding.update((25, bid))
    bank = reserve(parent, funding)

    def cut():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def pages(old):
        return [bank.words(u)[k:].tobytes().hex() for u, k in enumerate(old)]

    before = cut()
    for donor in (25, bid):
        advance_reserved(bank, [donor], reverse=reverse)
        assert bank.settled
    prep = pages(before)
    start = cut()
    mark = None
    if dose:
        target = int(bank.credit[W]) + tick
        advance_reserved(bank, {0: nm[0], 1: nm[1]}, limit=0)
        while bank.credit[W] < target:
            assert not bank.settled
            advance_reserved(bank, limit=1, reverse=reverse)
        assert bank.credit[W] == target
        mark = cut()[W] - start[W]
        advance_reserved(bank, {W: dose}, reverse=reverse)
    else:
        advance_reserved(bank, {0: nm[0], 1: nm[1]}, reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert bank.stock[parent.a.sink] - parent.stock[parent.a.sink] == funding.total()
    return prep, pages(start), mark


PAIRS = {
    10: [(96, 96), (96, 97), (96, 98), (96, 100), (98, 101), (96, 103)],
    3: [(96, 96), (96, 97), (96, 98), (96, 101), (100, 98), (101, 97)],
    23: [(96, 96), (96, 97), (96, 99), (96, 101), (100, 98), (103, 96)],
    16: [(96, 96), (96, 97), (96, 98), (96, 101), (100, 98), (96, 103)],
    7: [(96, 96), (96, 97), (96, 98), (96, 101), (100, 98), (96, 103)],
    14: [(96, 96), (96, 97), (96, 98), (97, 100), (101, 96), (103, 96)],
}


def cases():
    for bid, pairs in PAIRS.items():
        for start, nm in enumerate(pairs, 25):
            for i in range(-1, 6):
                yield nm, bid, 0 if i < 0 else start + i, 0 if i < 0 else 3


def acquire():
    jobs = tuple(cases())
    words, rows = {}, []
    for flip in (False, True):
        parent = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=flip)
        ).advance()
        for job in jobs:
            sample = trial(parent, *job, False)
            assert sample == trial(parent, *job, True)
            prep, free, mark = sample
            pages = [
                [words.setdefault(w, len(words)) for w in row] for row in (prep, free)
            ]
            rows.append([flip, *job, mark, *pages])
        print("Reversed priority", flip, len(jobs), "pairs of traversals", flush=True)
    return json.dumps([list(words), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates an absent archive.")
    raw = acquire()
    target = HERE / "matched.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print("Decompressed SHA-256", sha256(raw).hexdigest())

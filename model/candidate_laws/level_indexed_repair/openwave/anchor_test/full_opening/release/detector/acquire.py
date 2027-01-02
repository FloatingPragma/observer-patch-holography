"""Run four detector preparations on whole 5007 and record each local book."""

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
PROGRAMS = ((25, 9, 15), (25, 9, W, 15), (25, 15, 2), (25, 15, W, 2))


def one(parent, program, n, t, reverse):
    budget = Counter(program)
    budget.update({0: n, 1: n, W: 3 if t else 0})
    bank = reserve(parent, +budget)

    def dates():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def books(before):
        return [bank.words(i)[k:].tobytes().hex() for i, k in enumerate(before)]

    setup = []
    for u in program:
        before = dates()
        advance_reserved(bank, [u], reverse=reverse)
        assert bank.settled
        setup.append(books(before))
    assert bank.stock[:38].tolist() == [1] * 38
    opening = [int(bank.progress[0] % 2), bank.hand[:38].tolist()]
    start = dates()
    cut = None
    if t:
        goal = int(bank.credit[W]) + t
        advance_reserved(bank, {0: n, 1: n}, limit=0)
        while bank.credit[W] < goal:
            assert not bank.settled
            advance_reserved(bank, limit=1, reverse=reverse)
        assert bank.credit[W] == goal
        cut = dates()[W] - start[W]
        advance_reserved(bank, [W] * 3, reverse=reverse)
    else:
        advance_reserved(bank, {0: n, 1: n}, reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert (
        int(bank.stock[parent.a.sink]) - int(parent.stock[parent.a.sink])
        == budget.total()
    )
    return opening, cut, setup + [books(start)]


def cases():
    for program in PROGRAMS:
        for n in (96, 102):
            for t in (0, *range(25, 43)):
                yield program, n, t
    for n in (108, 120):
        for b, program in enumerate((PROGRAMS[0], (25, 10))):
            for t in (0, n - 56 + b):
                yield program, n, t


def collect():
    index = {}
    rows = []
    for f in (False, True):
        parent = Settlement(
            prepare(0, placement=1, seed=5007, stock=4, reverse_priority=f)
        ).advance()
        for program, n, t in cases():
            data = one(parent, program, n, t, False)
            assert data == one(parent, program, n, t, True)
            opening, cut, segments = data
            pages = [
                [index.setdefault(w, len(index)) for w in segment]
                for segment in segments
            ]
            rows.append([f, program, n, t, opening, cut, pages])
        print("Reversed", f, "cumulative cases", len(rows), flush=True)
    return json.dumps([list(index), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent file only.")
    raw = collect()
    target = HERE / "books.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print("Uncompressed SHA-256", sha256(raw).hexdigest())

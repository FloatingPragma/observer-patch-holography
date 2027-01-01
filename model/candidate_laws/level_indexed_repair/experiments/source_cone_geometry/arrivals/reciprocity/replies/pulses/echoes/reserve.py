"""Audit one remote supply failure and recover its size from two reports."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cut_clock.py"))
PIN = "1ff98433fcd23ff33c7dc311de7f87da362c66bb23c15fe52a08b867f8777cd6"


def rows():
    raw = (HERE / "reserve.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    yield from json.loads(gzip.decompress(raw))


def possible(residues, low=338, high=837):
    """Report all nonnegative loss counts below 144 for each possible date."""
    left, right = residues
    return [(n, (left-55*n) % 144)
            for n in range(low+(right-low) % 321, high+1, 321)]


def loss_counter(row):
    """Score only. Use incoming 564 marks in 567's own book."""
    lost = [0]
    for incoming, items in C["B"]["blocks"](row, 567):
        if incoming:
            payers = dict(items)
            assert 564 in payers
            lost.append(lost[-1]+(562 not in payers))
            if len(lost) == 989:
                break
    assert len(lost) == 989
    return lost


def check(row):
    books, rates = C["reports"](row)
    arms = C["devices"](row)
    sent, calls = C["match"](row, arms[520] | arms[524])
    near, children = C["tree"](row, 524, arms[524])
    weights = C["weights"](children, 516)
    lost = loss_counter(row)
    start = 103
    old = {tuple(n*f % 1 for f in rates): n for n in range(1, 941)}
    first = C["take"](524, children, sent, calls[start-1])
    origin = C["phase"](near, weights, first, True)
    damaged = [sum((book[start][0]-p[0]-(t-start)*rates[2*i]) % 1 != 0
                   for t, p in book.items()) for i, book in enumerate(books.values())]
    scores = Counter()
    mistakes = []
    for t in sorted(books[520].keys() & books[524].keys()):
        if not 440 < t <= 940:
            continue
        key = tuple((b[start][j]-b[t][j]) % 1 for b in books.values() for j in (0, 1))
        guess = old.get(key)
        if guess is None:
            scores["unlisted"] += 1
        elif guess != t-start:
            mistakes.append((t-start, guess))
        else:
            scores["old correct"] += 1
        tree = C["take"](524, children, sent, calls[t-1])
        new = (origin-C["phase"](near, weights, tree, True)) % 1
        residues = 144*key[0], 321*new
        assert all(r.denominator == 1 for r in residues)
        answers = [(n, m) for n, m in possible(tuple(map(int, residues))) if m <= 56]

        # Audit against the actual end at 567 after decoding.
        intake = calls[t-1]
        for u in (520, 609, 560, 567):
            intake = sent[intake[u]][2]
        stop = intake[564][2]+1
        assert stop == t-2
        target = t-start, lost[stop]-lost[start-2]
        scores["both correct" if answers == [target] else "failed"] += 1
    return [len(book) for book in books.values()], damaged, lost.index(1), lost[-1], scores, mistakes


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for row in rows():
        print(row["reverse"], check(row))

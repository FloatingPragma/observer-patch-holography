"""Reconstruct omitted readings from two coarser clock records at 774."""

from collections import Counter
from hashlib import sha256
from itertools import islice
from math import gcd
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phases.py"))
W, R, G = P["W"], P["R"], P["G"]
C = W["C"]


def fit(history, m):
    """The input is two streams of 110 retained bits each."""
    words = {v: C["train"](seq) for v, seq in history.items()}
    assert all(words.values())
    table = C["table"](words)
    n = len(table)
    return words, table, pow(m, -1, n) if gcd(n, m) == 1 else None


def predict(words, n, shift, distance):
    z = (shift*distance) % n
    letters = tuple(w[(z-1) % len(w)] for w in words.values())
    return z, letters, 1+sum(letters)


def measure(book, u, count, m, scores):
    rows = list(islice(R["blocks"]({u: book}, u, True), 120, 120+count))
    assert len(rows) == count and all(len(paid) == 3 for _, paid in rows)
    origin = 110*m
    payers = G["PAYERS"][u]
    history = {v: tuple(int(v in rows[i-1][0]) for i in range(m, origin+1, m))
               for v in payers}
    words, table, shift = fit(history, m)
    scores["period", len(table)] += 1
    assert (u == 197) == (shift is None)
    if shift is not None:
        assert len(table) == 165
        assert shift == {2: 83, 4: 124}[m]
        proposal = [predict(words, len(table), shift, k) for k in range(1, count-origin+1)]

    for t in range(origin+1, count+1):
        window = tuple(tuple(int(v in rows[t-1-m*j][0]) for j in reversed(range(len(w))))
                       for v, w in words.items())
        observed = table.get(window)
        if shift is None:
            if t % m:
                scores["unmatched"] += int(observed is None)
                scores["omitted"] += 1
            else:
                assert observed == ((t-origin)//m) % len(table)
            continue
        z, letters, credits = proposal[t-origin-1]
        assert observed == z
        assert letters == tuple(int(v in rows[t-1][0]) for v in payers)
        assert credits == len(rows[t-1][0])
        scores["omitted" if t % m else "retained"] += 1
        scores["first"] += int(t % m == 1)


def check():
    raw = (HERE / "phases.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == P["PIN"]
    scores = {(197, 2): Counter(), (774, 2): Counter(), (774, 4): Counter()}
    for rows, count in ((W["archive"](), 560), (json.loads(gzip.decompress(raw)), 720)):
        for row in rows:
            books, _ = R["tickets"](row, row)
            for (u, stride), values in scores.items():
                measure(books[u], u, count, stride, values)
    return {key: dict(counts) for key, counts in scores.items()}


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())

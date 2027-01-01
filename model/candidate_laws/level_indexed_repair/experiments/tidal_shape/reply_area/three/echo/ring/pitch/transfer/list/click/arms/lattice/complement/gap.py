"""Compare the two signed period changes across a gap in the measured windows."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
folder = next(
    (
        Path(x[len("--complement=") :])
        for x in sys.argv[1:]
        if x.startswith("--complement=")
    ),
    HERE,
)
L = run_path(str(folder / "plan.py"))
SHA = "8a423d7570a9fba767e335fca9397fcbfd68be9b24247d19a246ee9e45b54d09"


def gap(rows, starts, expected):
    # Twice sum (f(b)-f(a))(f(c)-f(d)) = f^T (A+A^T) f.
    A = [[0] * 4 for _ in range(4)]
    N = Counter()
    for row in rows:
        for j in starts:
            a, b, c, d = row[j : j + 4]
            A[b][c] += 1
            A[b][d] -= 1
            A[a][c] -= 1
            A[a][d] += 1
            u, v, w, x = (int(t in (1, 2)) for t in (a, b, c, d))
            N[(v - u) * (w - x)] += 1
    assert all(sum(line) == 0 for line in A)
    assert all(sum(column) == 0 for column in zip(*A))
    weights = {(i, j): A[i][j] + A[j][i] for i, j in combinations(range(4), 2)}
    assert tuple(weights.values()) == expected and min(expected) > 0
    total = N[1] - N[-1]
    assert 2 * total == -sum(weights[k] for k in ((0, 1), (0, 2), (1, 3), (2, 3)))
    print(starts, expected, "contrast", N, "sum", total)


def check():
    raw = decompress((folder / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    tables = {False: {}, True: {}}
    for pr, opening, log, words in json.loads(raw):
        b = tuple(map(bytes.fromhex, words))
        assert L["P"]["triggers"](b, pr, L["PULSES"]) == log
        row = L["readings"](b)
        assert len(row) == 100 and tuple(opening) not in tables[pr]
        tables[pr][tuple(opening)] = row
    rows = tables[False].values()
    assert len(rows) == 80 and tables[False] == tables[True]
    for s in zip(*rows, strict=True):
        assert Counter(s) == {0: 12, 1: 21, 2: 21, 3: 26}
    gap(rows, range(26, 97), (29, 46, 271, 331, 64, 25))
    gap(rows, range(26, 97, 2), (32, 54, 134, 165, 69, 21))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

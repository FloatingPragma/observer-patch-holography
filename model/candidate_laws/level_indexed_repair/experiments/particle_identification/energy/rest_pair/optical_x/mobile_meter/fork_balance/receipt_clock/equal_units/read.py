"""Check every observed full-word substitution for two equally priced standards."""

from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parent / "read.py"))["CLOCK"]
PERIOD = 368


def distances(size):
    return [min(i, size - i) for i in range(size)]


def check(source):
    words = {}
    for label, row in source.items():
        CLOCK["cycle"](row, PERIOD)
        counts = CLOCK["observed"](row)[21:]
        windows = [counts[j : j + PERIOD] for j in range(PERIOD)]
        assert len(set(windows)) == PERIOD
        words[label] = windows
    z, t, n = (words[label] for label in ("Z", "T", "N"))
    assert t == z[1:] + z[:1] and n == z[248:] + z[:248]
    assert all(sum(window) == 3 for window in z)
    for size, shift in ((PERIOD, 248), (16, 8)):
        assert PERIOD % size == 0
        # The actual edges join all distinct phase classes under the assumed
        # identification of T with Z, for any proposed function on one word.
        index = {word: j % size for j, word in enumerate(z)}
        successor = {index[a]: index[b] for a, b in zip(z, t, strict=True)}
        assert len(successor) == size and all(
            successor[i] == (i + 1) % size for i in successor
        )
        position, seen = 0, set()
        while position not in seen:
            seen.add(position)
            position = successor[position]
        assert position == 0 and len(seen) == size
        d = distances(size)
        steps = d[shift]
        witness = [Fraction(min(x, steps), steps) for x in d]
        err = max(abs(witness[i] - witness[successor[i]]) for i in seen)
        assert abs(witness[index[n[0]]] - witness[index[z[0]]]) == 1
        assert err == Fraction(1, steps)
        print(
            size,
            "distinct observed phases; unit N/Z separation requires a T/Z error of at least",
            err,
        )
    return words


if __name__ == "__main__":
    assert __debug__
    with gzip.open(HERE.parent / "books.json.gz", "rt") as data:
        records = json.load(data)
    assert set(records) == {"5/1", "6/-1"}
    for cut, row in records.items():
        print(cut)
        check(row["sources"])

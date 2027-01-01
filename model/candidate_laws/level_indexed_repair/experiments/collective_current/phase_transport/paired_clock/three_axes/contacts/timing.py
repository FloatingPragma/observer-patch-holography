"""Check both spacing proposals against every matched operation in 85 books."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))
DATES = run_path(str(HERE.parents[1] / "period_bounds/check.py"))
B = LAB["B"]


def orders(books, marks):
    _, _, sends, receives = LAB["GRAPH"](books)
    edges = set()
    for key, (x, i) in sends.items():
        y, j = receives[key]
        edges.add((x, i+1, y, j+1))
    for x, word in books.items():
        edges.update((x, i, x, i+1) for i in range(1, len(word)))
    receipts = {
        x: [i for i, op in enumerate(word, 1) if op >= 3]
        for x, word in books.items()
    }
    for pair in marks:
        for index, (x, _, seq) in enumerate(pair):
            y = pair[1-index][0]
            for i, n in zip(receipts[x], seq, strict=True):
                if n:
                    edges.add((y, receipts[y][n-1], x, i))
    return edges


def dates():
    results = {}
    for (level, _, _, _, q), books, marks in LAB["TRAIN"]["records"](True):
        if level != 202 or q not in (15, 31):
            continue
        assert len(books) == 85
        word = books[B]
        assert len(word) >= 54 and word[:6] == (4, 5, 3, 0, 1, 2)
        assert word[6:] == word[:-6]
        assert len(set(word[2:7])) == 5
        edges = orders(books, marks)
        for n in (12, 16):
            # One fine step each from operation 3 through the next 1.
            gaps = (n-8, 4, 1, 1, 1, 1)
            assert sum(gaps) == n
            dates_b = [0]
            for i in range(len(word)-1):
                dates_b.append(dates_b[-1] + gaps[i % 6])
            labels = {}
            for t, code in zip(dates_b, word, strict=True):
                assert labels.setdefault(t % n, code) == code
            assert len(labels) == 6
            # A twelve-operation period holds two consecutive groups.
            ticks = tuple(k*(12000//n) for k in gaps*2)
            DATES["witness"](edges, dict.fromkeys(books, 24000), True, {B: ticks})
            results[q, n] = (n//4 * LAB["cost"](5), Fraction(n-1, 2))
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(dates())

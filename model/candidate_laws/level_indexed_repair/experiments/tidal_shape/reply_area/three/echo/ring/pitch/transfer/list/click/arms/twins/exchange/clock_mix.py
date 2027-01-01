"""Can two clocks with independent weights on issues and receipts fit first notices?"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

M = run_path(str(Path(__file__).resolve().with_name("middle.py")))
SHORT = 103, 105, 109
LONG = 70, 79, 110


def records():
    # For each threshold keep the first report and its full interval of
    # possible working issues. No choice of shared origin enters these dates.
    rows = {}
    for n, _, _, sent, receipts, dates, hi, actual, key, lo in M["crossings"](
        (79, *SHORT)
    ):
        book = rows.setdefault(key[:-1], {}).setdefault(key[-1], {})
        for j, t in enumerate((70, n, 110)):
            entry = (sent[j] + lo[j], sent[j] + hi[j], actual[j], dates[j], receipts[j])
            assert book.setdefault(t, entry) == entry
    assert len(rows) == 256
    for key, books in rows.items():
        assert set(books) == {19, 40}
        yield key, books


def position(v):
    assert v[0] < v[1] < v[2]
    return F(v[1] - v[0], v[2] - v[0])


def spans(v):
    return v[1] - v[0], v[2] - v[0]


def clocks(book, tests):
    first, last, mark, arrive, receipt = zip(*(book[t] for t in tests), strict=True)
    choices = list(
        product(*(range(a, b + 1) for a, b in zip(first, last, strict=True)))
    )
    assert choices
    return choices, mark, arrive, receipt


def bounds(book):
    choices, mark, arrive, receipt = clocks(book, SHORT)
    dispatch = [position(v) for v in choices] + [position(mark)]
    notice = [position(arrive), position(receipt)]
    return min(dispatch), max(dispatch), min(notice), max(notice)


def touching(book, back):
    choices, mark, arrive, receipt = clocks(book, SHORT)
    assert set(map(spans, choices)) == {(2, 11), (3, 11)}
    assert (spans(mark), spans(arrive), spans(receipt)) == ((1, 6), (3, 11), (2, 6))
    choices, mark, arrive, receipt = clocks(back, LONG)
    assert len(choices) == 1
    k, total = spans(choices[0])
    assert k in (17, 19) and total == 79
    assert spans(arrive) == (18, 79) and spans(mark) == spans(receipt) == (9, 40)
    return k


def check():
    table = Counter()
    reverse = Counter()
    for key, books in records():
        pairs = {u: bounds(b) for u, b in books.items()}
        # Select the direction with the strongest separation on these books.
        u = max(pairs, key=lambda x: pairs[x][2] - pairs[x][1])
        p, r, s, q = pairs[u]
        assert r <= s
        table[p, r, s, q] += 1
        if r < s:
            assert s - r >= F(5, 132)
        else:
            reverse[touching(books[u], books[59 - u])] += 1
    assert table == {
        (F(3, 11), F(1, 3), F(5, 11), F(1, 2)): 96,
        (F(3, 11), F(5, 12), F(5, 11), F(1, 2)): 96,
        (F(1, 6), F(3, 11), F(1, 3), F(1, 3)): 32,
        (F(1, 6), F(3, 11), F(3, 11), F(1, 3)): 32,
    }
    assert reverse == {17: 8, 19: 24}
    short = min(F(3, 11) - F(1, 6), F(1, 3) - F(3, 11))
    drift = max(abs(F(i, 79) - F(9, 40)) for i in (17, 18, 19))
    assert short == F(2, 33) and drift == F(49, 3160)
    assert F(40, 79) < F(6, 11)
    # Eliminate the sum of the two unknown receipt shares.
    guarantee = F(1, 79) * short / (short + drift)
    assert guarantee == F(80, 7937) > F(1, 100)
    for row, n in table.items():
        print(n, *row)
    print("Reverse direction", reverse)
    print("Minimum guaranteed discrepancy in at least one fraction", guarantee)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

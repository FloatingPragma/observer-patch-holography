"""Predict free receipt counts from restored purchases, then open the journals."""

from fractions import Fraction as F
from gzip import decompress
from itertools import product
import json
from math import gcd
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BRANCH = HERE.parent / "branch"
B = run_path(str(BRANCH / "read.py"))
R = B["R"]
P, A, X, Y = B["ROUTE"]
S = 13


def rows(path):
    return json.loads(decompress(path.read_bytes()))


def letters(lines):
    return list(map(bytes.fromhex, lines))


def credits(word):
    return len(word) - sum(word.count(j) for j in range(3))


def read_opening(base, graph, extra, books):
    budget = [extra * int(i == S) for i in range(len(books))]
    hand, lane, *_ = R["settle"](base, graph, budget, base["first"], 0, books, 1)
    for w, n in zip(books, budget, strict=True):
        assert len(w) == 2 * credits(w) + n
    return hand, lane


def rooted(books, doors):
    """Last payment in each book. Every resulting path must end at collection."""
    last = [
        d[next(k for k in reversed(w) if k < 3)]
        for d, w in zip(doors, books, strict=True)
    ]
    for u in range(len(books)):
        for _ in books:
            if u == len(books):
                break
            u = last[u]
        assert u == len(books)


def forecast(row, graph, hand, lane, price):
    doors, _ = graph
    assert [v for v in doors[S] if v < len(doors)] == [P]
    for i, d in enumerate(doors):
        assert all(i in doors[v] for v in d if v < len(doors))
    turns = {}
    for c in B["ROUTE"]:
        tails = letters(row["purchases"][f"{row['sites'][c]}-{price}"])
        budget = [price * int(j == c) for j in range(len(doors))]
        assert R["settle"](row, graph, budget, hand, lane, tails, 1)[0] == hand
        assert all(w.count(0) == w.count(1) == w.count(2) for w in tails)
        turns[c] = [w.count(0) for w in tails]

    # Convert the P purchase to an increase in the initial excess at S.
    gain = turns[P].copy()
    gain[S] += price
    assert all(v > 0 and v % 3 == 0 for v in gain)
    assert all(
        3 * gain[i] - sum(gain[j] for j in d if j < len(doors)) == 3 * price * (i == S)
        for i, d in enumerate(doors)
    )
    pilot = gain[S] // 3
    assert gcd(pilot, gain[P] // 3) == 1

    # Remove S for a bound using the actual number of pilot receipts.
    # Each independent purchase column gives one row by reciprocity.
    bounds = {}
    for c in B["ROUTE"]:
        m = {
            k: F(turns[c][k], price)
            - F(turns[c][P] * turns[P][k], price * (3 * price + turns[P][P]))
            for k in range(len(doors))
            if k != S
        }
        assert all(x > 0 for x in m.values())
        assert all(
            3 * m[k] - sum(m.get(j, 0) for j in doors[k]) == int(k == c) for k in m
        )
        assert 3 * m[P] == F(gain[c], pilot)
        loose = 6 * sum(m.values())
        tight = 0
        for j in m:
            values = [m.get(k, 0) for k in doors[j]]
            tight += max(abs(3 * v - sum(values)) for v in values)
        assert 0 < tight <= loose
        bounds[c] = (3 * m[P], loose, tight)
    return gain, pilot, bounds


def transfer(small, large, gain, pilot, slot, n):
    delta = []
    for i, (a, b) in enumerate(zip(small, large, strict=True)):
        assert b.startswith(a)
        tail = b[len(a) :]
        assert tail.count(0) == tail.count(1) == tail.count(2) == n * gain[i] // 3
        if i != S:
            assert credits(tail) == n * gain[i]
        if i == P:
            assert tail.count(slot) == n * pilot
        delta.append(tail)
    return delta


def trial(row, extra_books, other, added):
    graph = B["chart"](row, added)
    doors, slots = graph
    slot = slots[P][S]
    small = letters(row["words"])
    h, lane = read_opening(row, graph, 300, small)
    rooted(small, doors)
    price = 29778 if added else 5894
    gain, pilot, bounds = forecast(row, graph, h, lane, price)
    assert (pilot, *(gain[i] for i in B["ROUTE"])) == (
        (11383, 13113, 5190, 2457, 1128) if added else (2253, 2595, 1026, 483, 216)
    )

    # The prediction above uses only the 300-unit opening and the survey.
    all_books = {300: small, 24000: letters(other["words"]), **extra_books}
    assert set(all_books) == {
        300,
        24000,
        600,
        600 + price,
        300 + price - 1,
        300 + price,
        300 + 3 * price // 2,
        300 + 3 * price - 1,
        300 + 3 * price,
        300 + 6 * price,
    }
    end = {}
    for amount, books in all_books.items():
        end[amount] = read_opening(row, graph, amount, books)[0]
        f = books[P].count(slot)
        for c, (rate, loose, tight) in bounds.items():
            assert abs(credits(books[c]) - rate * f) <= tight <= loose
    long_book = all_books[24000]
    f = long_book[P].count(slot)
    assert (f, credits(long_book[X]), credits(long_book[Y])) == (
        (9175, 1980, 909) if added else (9174, 1969, 880)
    )

    unit = transfer(small, all_books[300 + price], gain, pilot, slot, 1)
    for n in (1, 3, 6):
        dose = 300 + n * price
        assert end[dose] == h
        tails = transfer(small, all_books[dose], gain, pilot, slot, n)
        assert tails == [w * n for w in unit]
        if n != 6:
            assert end[dose - 1] != h
            for i, (a, b) in enumerate(
                zip(all_books[dose - 1], all_books[dose], strict=True)
            ):
                if i == S:
                    assert b[:-1] == a and b[-1] < 3 and doors[S][b[-1]] == len(doors)
                else:
                    assert b == a

    rooted(all_books[600], doors)
    assert end[600] == end[600 + price]
    moved = transfer(all_books[600], all_books[600 + price], gain, pilot, slot, 1)
    assert all(
        len(a) == len(b) and b in a + a for a, b in zip(unit, moved, strict=True)
    )
    return bounds


def check():
    original = rows(BRANCH / "books.json.gz")
    fresh = {}
    for name in ("free.json.gz", "short.json.gz"):
        for payer, priority, added, amount, books in rows(HERE / name):
            pack = fresh.setdefault((payer, priority, added), {})
            assert amount not in pack
            pack[amount] = letters(books)
    assert len(fresh) == 8 and sum(map(len, fresh.values())) == 64
    estimates = {}
    for j, key in enumerate(product((19, 21), (False, True), (False, True))):
        payer, priority, added = key
        base, other = original[j], original[j + 8]
        assert base["sites"][S] == payer and base["priority"] == priority
        assert base["stock"][S] == 301 and other["stock"][S] == 24001
        assert all(
            base[k] == other[k]
            for k in ("sites", "first", "doors", "incoming", "priority")
        )
        bounds = trial(base, fresh[key], other, added)
        assert estimates.setdefault(added, bounds) == bounds
    for c, k in ((Y, 1), (X, 2)):
        a, b = estimates[False][c], estimates[True][c]
        for f in (9174, 9175):
            assert a[0] * f + a[k] < b[0] * f - b[k]
    print("64 free releases. Six repeated words and the shifted controls agree.")
    for added in (False, True):
        print(
            "With 35" if added else "Original",
            [str(estimates[added][i][0]) for i in B["ROUTE"]],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

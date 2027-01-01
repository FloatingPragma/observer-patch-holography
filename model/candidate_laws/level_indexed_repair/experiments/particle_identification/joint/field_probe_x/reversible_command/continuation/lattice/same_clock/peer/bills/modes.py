"""Finite predictions for the four-grant expenditure, and its minimality."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[2] / "replay.py"))
S = R["S"]
ORDERS = ("PNNWWPNNWP", "NNNNWWWPPP")
REPLIES = tuple(product(range(3), repeat=2))
OUTLETS = tuple(product("WPZ", (1, 2)))


def vector(reply, word):
    payments = Counter(S["outputs"](R["BY_READING"][reply], word))
    return tuple(payments[u] for u in OUTLETS)


def accounts(row):
    return row[0] + row[1], row[5]


def edges(word):
    bills = [{vector((a, b), word) for b in range(3)} for a in range(3)]
    return sum(bool(x & y) for x, y in combinations(bills, 2))


def spectrum(values):
    mean = F(sum(values), 9)
    total = sum((x - mean) ** 2 for x in values)
    assert total
    slow = 3 * sum((F(sum(values[i : i + 3]), 3) - mean) ** 2 for i in (0, 3, 6))
    q = slow / total
    return mean, tuple(q * F(7, 16) ** k + (1 - q) * F(1, 16) ** k for k in (0, 1, 2))


def expected(order):
    outputs = [vector(x, order[:4]) for x in REPLIES]
    assert all(sum(v) == 4 and max(v) == 1 for v in outputs)
    return tuple(
        spectrum(column) for column in zip(*(accounts(v) for v in outputs), strict=True)
    )


def proof():
    census = [Counter(edges(g) for g in product("NWPZ", repeat=n)) for n in range(1, 5)]
    assert census == [{3: 4}, {3: 16}, {3: 55, 2: 9}, {3: 195, 1: 36, 0: 25}]
    for order in ORDERS:
        for x in REPLIES:
            assert vector(x, order) == (2, 2, 2, 2, 1, 1)
            s = R["BY_READING"][x]
            for letter in order:
                s = S["step"](s, letter)[0]
            assert s == R["BY_READING"][x]
    for x in REPLIES:
        assert accounts(vector(x, "PNNW")) == (
            2 - int(x[0] == 1),
            int(x in {(0, 0), (1, 2), (2, 0)}),
        )
    assert expected(ORDERS[0]) == (
        (F(5, 3), (1, F(7, 16), F(49, 256))),
        (F(1, 3), (1, F(1, 16), F(1, 256))),
    )
    assert expected(ORDERS[1]) == (
        (F(4, 3), (1, F(7, 16), F(49, 256))),
        (F(5, 9), (1, F(17, 80), F(101, 1280))),
    )
    return census


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(proof())
    for order in ORDERS:
        print(order, expected(order))

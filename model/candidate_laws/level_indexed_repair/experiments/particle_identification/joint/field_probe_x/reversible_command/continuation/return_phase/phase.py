"""Decode the order-18 response solely from Z's later issues and receipts."""

from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "read.py"))
S, LOAD, Z = M["S"], M["LOAD"], M["Z"]


def word(row):
    return bytes.fromhex("".join(e["words"][str(Z)] for e in row))


def codebook(rows, n, m):
    result = {}
    for text, alpha in rows:
        assert len(text) >= n
        if result.setdefault(text[:n], alpha % m) != alpha % m:
            return None
    return result


def classify():
    # The image of the generators of Z/18 x Z/3 gives every additive reading.
    def maps(k):
        return [
            (a, b)
            for a, b in product(range(k), repeat=2)
            if 18 * a % k == 3 * b % k == 0 and 7 * a % k == 1
        ]

    assert maps(3) == [(1, 0), (1, 1), (1, 2)]
    assert maps(9) == [(4, 0), (4, 3), (4, 6)]
    assert maps(18) == [(13, 0), (13, 6), (13, 12)]
    assert not maps(27)
    assert {(a % 3, b % 3) for a, b in maps(9)} == {(1, 0)}
    # W vs P is the direct test of whether the second coefficient is audible.
    for k in (3, 9, 18):
        assert [b for a, b in maps(k) if (a + b) % k == (a - b) % k] == [0]


def main():
    classify()
    recorded = LOAD(HERE / "books.json.gz")
    transient = LOAD(HERE / "transient.json.gz")
    fixed = None
    for mount, panel in recorded.items():
        ordinary = panel["ordinary"]
        recurring = [
            (word(row["drive"]), S["direct"](name)[0]) for name, row in ordinary.items()
        ]
        assert word(ordinary["W"]["drive"]) == word(ordinary["P"]["drive"])
        extra = [
            (word(row["drive"]), S["charge"](tuple(map(int, keys)))[0])
            for keys, row in transient[mount].items()
        ]
        for data, length, size in ((recurring, 20, 36), (recurring + extra, 21, 42)):
            assert codebook(data, length - 1, 3) is None
            decoder = codebook(data, length, 18)
            assert decoder and len(decoder) == size
        if fixed is None:
            fixed = decoder
        assert decoder == fixed
        for branch, arms in panel["routes"].items():
            readings = [fixed[word(arms[arm])[:21]] for arm in ("intact", "withdrawn")]
            scaled = [a * 13 % 18 for a in readings]
            assert (scaled[0] - scaled[1]) % 18 == 13
            print(mount, branch, "Z clock", scaled, "difference 13, ninths 4, thirds 1")
        # The 21st entry falls at one of two local receipt dates.
        dates = sorted({sum(d >= 3 for d in w) for w in fixed})
        assert dates == [2, 3]
        print(mount, "credits at decision", dates)


if __name__ == "__main__":
    assert __debug__
    main()

"""Matched local words on the second pilot placement. No completion of free dates."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DATES = run_path(str(HERE.parent / "dates.py"))
READ = DATES["READ"]


def check():
    lab = READ["archive"]("pilot")[1]
    p, h, d, s, x, f, y = lab["sites"]
    assert (p, h, s, x, f, y) == (1728332, 1728345, 1728335, 1728330, 1727667, 1727670)
    chart = {int(u): v for u, v in lab["chart"].items()}
    run = lab["runs"]["pilot"]
    READ["replay"](lab["sites"], chart, "pilot", run, lab["marks"], True)
    books = {int(u): bytes.fromhex(v) for u, v in run["words"].items()}
    sent, receipts = DATES["BASE"]["match"](chart, books)
    assert len(sent) == 19116
    for u, word, a, b in (
        (s, "40", 61, 195),
        (f, "501", 20, 74),
        (x, "3132303", 9, 45),
        (x, "3132303", 57, 21),
        (y, "30", 13, 37),
    ):
        for j in (a, b):
            assert books[u][j - 1 : j - 1 + len(word)] == bytes(map(int, word))

    # Marked receipts on X and Y. Number operations from one throughout.
    links = {
        x: {9: 26, 15: 44, 21: 62, 27: 79, 45: 126, 51: 144, 57: 162, 63: 180, 69: 196},
        y: {7: 22, 13: 40, 25: 76, 37: 112},
    }
    marks = {}
    for leaf, mid, name in ((x, s, "X"), (y, f, "Y")):
        report = READ["read_marks"](lab, "pilot", name)
        for j, n in links[leaf].items():
            assert sent[mid, n] == (leaf, j)
            ordinal = receipts[leaf].index(j) + 1
            k, q, *_ = report[ordinal]
            assert 1 <= q <= 104
            marks[leaf, j] = (k, DATES["block"](p, mid, n, books, sent))
    assert marks == {
        (x, 9): (11, None),
        (x, 15): (19, None),
        (x, 21): (27, None),
        (x, 27): (34, None),
        (x, 45): (51, (True, 4)),
        (x, 51): (59, None),
        (x, 57): (67, None),
        (x, 63): (75, None),
        (x, 69): (81, (False, 4)),
        (y, 7): (4, None),
        (y, 13): (8, None),
        (y, 25): (16, (False, 3)),
        (y, 37): (24, (False, 3)),
    }

    # P dates are fixed by its ordered triples and local H receipts.
    for j, mid, n in (
        (140, s, 61),
        (424, s, 195),
        (21, f, 20),
        (83, f, 74),
        (46, f, 43),
        (129, f, 116),
    ):
        assert sent[p, j] == (mid, n)
    for j, n in ((14, 41), (38, 114)):
        assert sent[y, j] == (f, n)
        assert books[f][n - 1 : n + 2] == bytes((3, 4, 5))
    pword = books[p]
    marker = 3 + chart[p][1].index(h)

    def price(delta):
        # Twice the durations in slots. Every expression is affine in delta.
        T = 30 + 4 * delta
        phase = (0, 2, 6, 22 + 2 * delta, 24 + 2 * delta, 28 + 2 * delta)
        flight = 8

        def launch(j):
            code = pword[j - 1]
            assert code < 3
            k = pword[: j - 1].count(marker)
            assert k == pword[:j].count(0) - 1
            return k * T + phase[code]

        def receive(leaf, j):
            k, other = marks[leaf, j]
            offset = phase[4]
            if other is not None:
                earlier, code = other
                offset = phase[code] + (delta if earlier else -delta)
            return k * T + offset

        def relay(leaf, j, issue):
            return receive(leaf, j) - launch(issue) - 2 * flight

        # The two Y issues enter F on code 3. The next code 5 is paid by P.
        gap = delta + phase[5] - phase[3]
        pairs = (
            (relay(x, 21, 140), relay(x, 69, 424)),
            (relay(y, 7, 21), relay(y, 25, 83)),
            (receive(x, 15) - receive(x, 9), receive(x, 51) - receive(x, 45)),
            (launch(129) - gap - receive(y, 37), launch(46) - gap - receive(y, 13)),
        )
        differences = tuple(a - b for a, b in pairs)
        assert differences == (delta, 2 + delta, delta, 2 + delta)
        # X alone can also cancel the same local word to recover one period.
        long = receive(x, 63) - receive(x, 57)
        short = receive(x, 27) - receive(x, 21)
        assert (long, short) == (8 * T, 7 * T)
        assert long - short == {1: 34, 2: 19}[delta] * differences[2]
        return pairs

    a, b = price(1), price(2)
    assert a == ((8, 7), (10, 7), (272, 271), (4, 1))
    assert b == ((10, 8), (12, 8), (304, 302), (6, 2))
    return a, b


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())

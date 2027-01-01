"""Add the last of X's three neighbours to the same calibration test."""

from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

PREV = run_path(str(Path(__file__).with_name("check.py")))


def contact(book, slot, n):
    return book.date[book.at[slot][n - 1]]


def past(book, t, k):
    i = book.date.index(t)
    assert i >= k - 1 and book.word[i] >= "3"
    return book.word[i - k + 1 : i + 1]


def compare(seed, row, memory, extended, variable=False):
    x, p, d = PREV["read"](row)
    c = PREV["Book"](PREV["C"], row["books"][str(PREV["C"])])
    p0 = contact(p, 2, 746)
    d0 = contact(d, 0, 744)
    one = seed == 1481
    if one:
        assert [contact(p, 5, n) for n in (752, 753, 754)] == [2252, 2255, 2258]
        assert [contact(c, 5, n) for n in (752, 753)] == [2255, 2256]
        assert [contact(c, 1, n) for n in (753, 754)] == [2255, 2258]
        for i in range(3):
            assert past(p, 2252 + i, 52) == past(p, 2255 + i, 52)
        assert past(p, 2252, 53) != past(p, 2255, 53)
    for j in range(9):
        t = 2237 + 3 * j
        assert (
            contact(x, 1, 747 + j)
            == contact(x, 0, 747 + j)
            == contact(x, 5, 747 + j)
            == t
        )

    # All numerical dates are in sixths of the comparison unit.
    def span(base, start, steps):
        t = {base: start}
        for j, z in enumerate(steps, base):
            t[j + 1] = t[j] + z
        return t

    n = 9 if extended else 8
    # X sees the third receipt of each block at the credit shared by
    # the X-to-C and X-to-P issues. X has just received from C.
    r = 6 if one or not variable else 12
    pilot = r // 2
    side = (12 + r) // 2
    x_len = [6, 6, r, 6, 12, r] * 4
    if extended:
        x_len += [6, 6, 12 if one else r]
    tx = span(2235, -6, x_len)
    p_len = [r, 6, 6, 6 + r, 6, 6] * 4
    if extended:
        p_len += [12, 6, 6] if one else [6, 6 + r]
    tp = span(p0, -6 - pilot, p_len)
    cycle = [12, 2, 2, 2, 12, 12] if one else [6, 6, r // 3, r // 3, r // 3, 18 + r]
    td = span(d0, -3, (cycle * 5)[: contact(d, 5, 745 + n) - d0])
    tc = {}
    for j in range(n):
        t = tx[2237 + 3 * j]
        for credit, v in (
            (contact(c, 1, 747 + j), t - side),
            (contact(c, 5, 747 + j), t + side),
        ):
            assert tc.setdefault(credit, v) == v
    for a, b in pairwise(sorted(tc)):
        for t in range(a + 1, b):
            tc[t] = tc[a] + F((tc[b] - tc[a]) * (t - a), b - a)
    k = 57 if extended and not variable else 53
    for label, book, times in (("X", x, tx), ("D", d, td), ("P", p, tp), ("C", c, tc)):
        for u, v in pairwise(sorted(times)):
            dt = times[v] - times[u]
            assert v == u + 1 and dt > 0
            key = (label, past(book, u, k))
            assert memory.setdefault(key, dt) == dt, (label, u, dt, memory[key])
    for j in range(n + 1):
        assert tx[contact(x, 3, 746 + j)] - tp[contact(p, 2, 746 + j)] == pilot
        if j == n:
            break
        assert tp[contact(p, 5, 747 + j)] - tx[contact(x, 0, 747 + j)] == pilot
        assert tx[contact(x, 4, 744 + j)] - td[contact(d, 0, 744 + j)] == 3
        assert td[contact(d, 5, 746 + j)] - tx[contact(x, 2, 746 + j)] == 3
        assert tx[contact(x, 5, 747 + j)] - tc[contact(c, 1, 747 + j)] == side
        assert tc[contact(c, 5, 747 + j)] - tx[contact(x, 1, 747 + j)] == side
    print(seed, k, 6 * n + 1, "matched contacts")


def main():
    rows = PREV["archive"](
        "ordinary.json.gz",
        "2a2bdcfc58a20fddfdff7927a083a44f0227015d4188b37df5b604c0e73c4ae4",
    )
    for extended, variable in ((False, False), (True, False), (True, True)):
        memory = {}
        for seed in (1481, 1488):
            compare(seed, rows[str(seed)]["banks"]["blank"], memory, extended, variable)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

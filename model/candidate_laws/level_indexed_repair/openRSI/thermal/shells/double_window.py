"""A double payout timed on two local records. See DOUBLE_WINDOW.md."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("relay_mark.py")))


def verify(op, rev, menu, words, marks):
    books, _, _, payout = R["replay_marks"](op, rev, menu, words, marks)
    graph = R["R"]["graph"](books)
    send = [i for i, v in enumerate(books[23], 1) if v == -40]
    ret = [i for i, v in enumerate(books[23], 1) if v == 40]
    recv = [i for i, v in enumerate(books[40], 1) if v == 23]
    back = [i for i, v in enumerate(books[40], 1) if v == -23]
    chosen = {}
    for j in (4, 7, 10):
        c = next(v for v in payout if v[1] >= send[j - 1])
        assert send[j - 1] == c[1] - (j == 7)
        assert recv[j - 1] < back[(j - 1) // 3] < recv[j]
        chosen["C", j] = c
        chosen["R", j] = (40, recv[j - 1])
        chosen["T", j] = (23, ret[(j - 1) // 3])
    chosen["S", 7] = (23, send[6])
    assert [chosen["C", j][1] for j in (4, 7, 10)] == [20, 40, 56]
    assert [chosen["T", j][1] for j in (4, 7, 10)] == [22 - rev, 42 - rev, 58 - rev]
    assert chosen["S", 7] == (23, 39)
    # Identify the entire induced order without any service rank.
    levels = [
        ["C4"],
        ["R4"],
        ["T4"],
        ["S7"],
        ["C7", "R7"],
        ["T7"],
        ["C10"],
        ["R10"],
        ["T10"],
    ]
    ranks = {
        chosen[key[0], int(key[1:])]: i for i, row in enumerate(levels) for key in row
    }
    assert len(ranks) == 10
    past = {}
    for v, parents in graph.items():
        before = set().union(*(past[u] for u in parents))
        if v in ranks:
            assert before == {u for u in ranks if ranks[u] < ranks[v]}
            before.add(v)
        past[v] = before
    # In posting units, R7 must be strictly between issue 39 and the mean return date.
    ceiling = F(chosen["T", 4][1] + chosen["T", 10][1], 2)
    assert ceiling == 40 - rev
    if not rev:
        witness = {v: F(v[1]) for v in ranks if v[0] == 23}
        for j, i in ((4, 43), (7, 79), (10, 115)):
            witness[chosen["R", j]] = F(i, 2)
        assert all(
            witness[u] < witness[v] for u in ranks for v in ranks if ranks[u] < ranks[v]
        )
    # A common early payment at the same T4 and T10 offsets. Move C7 on either side.
    for a in (38, 40):
        v = [20, 21, 22, 36, a, 39, 42, 56, 57, 58]
        rankseq = [0, 1, 2, 3, 4, 4, 5, 6, 7, 8]
        assert all(
            x < y
            for i, x in enumerate(v)
            for j, y in enumerate(v)
            if rankseq[i] < rankseq[j]
        )
        assert v[1] + v[8] == 2 * v[5]
        assert (v[4] > v[5]) == (a == 40)


def check():
    count = 0
    for key, op, *rows in R["A"]["read"]():
        assert key[1:] == [0, 0, 1, 113, 118]
        for menu, words, marks in rows:
            if not menu[-1]:
                assert menu == [
                    21,
                    40 + 20 * (count % 5),
                    38,
                    40 + 20 * (count % 5),
                    10,
                    0,
                ]
                verify(op, key[0], menu, words, marks)
                count += 1
    assert count == 10
    print(count, "books. Only completion 7 and receipt 7 are incomparable.")
    print(
        "Posting dates admit 39 < R7 < 40 at ordinary priority. Reversed requires 39 < R7 < 39."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

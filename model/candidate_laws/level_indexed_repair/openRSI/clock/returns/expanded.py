"""Two lower bounds on the new square, two attaining calendars on all panels."""

from pathlib import Path
from runpy import run_path

SQ = run_path(str(Path(__file__).with_name("relay_square.py")))
T = SQ["TEST"]


def transfer(row):
    words, entries = T["FRAME"]["records"](row)

    def link(u, v, j):
        a = T["nth"](words[u], -v, j)
        b = T["nth"](words[v], u, j)
        return entries[u][:a], entries[v][:b]

    return link


def receipts(prefix):
    return sum(e[0] > 0 for e in prefix)


def reversal(rows):
    # Only the last threshold of 23 changes.
    a, b = rows[376], rows[383]
    assert [r[:6] for r in (a, b)] == [[True, 0, 0, 1, 119, z] for z in (112, 119)]
    assert [g for g in a[6] if g[0] != 23] == [g for g in b[6] if g[0] != 23]
    left, right = map(transfer, (a, b))
    for u, v in [(3, 8), (8, 19), (19, 8)]:
        for j in (1, 2):
            assert left(u, v, j) == right(u, v, j)
    x, y, r = (3, 8, 20), (8, 19, 39), (19, 8, 78)
    assert left(*x)[0] == right(*x)[0]
    assert left(*y)[1] == right(*y)[1]
    assert left(*r)[0] == right(*r)[0]
    assert [len(left(*x)[1]), len(left(*y)[0])] == [233, 234]
    assert [len(right(*y)[0]), len(right(*r)[1]), len(right(*x)[1])] == [233, 234, 235]
    assert [len(right(*y)[1]), len(right(*r)[0])] == [270, 273]
    assert [SQ["reading"](row)[0] for row in (a, b)] == [1, 0]
    print("X before Y versus Y, return, X. Reports P = 1, 0.")


def chain(rows):
    a, b, c, d = [rows[j] for j in (392, 471, 384, 391)]
    assert [r[:6] for r in (a, b, c, d)] == [
        [True, 0, 1, i, e, f]
        for i, e, f in ((0, 113, 112), (1, 114, 119), (0, 112, 112), (0, 112, 119))
    ]
    aa, bb, cc, dd = map(transfer, (a, b, c, d))
    u, v, m = (21, 8, 20), (19, 8, 76), (8, 21, 39)
    assert [receipts(t(*m)[1]) for t in (aa, bb, cc, dd)] == [59, 59, 59, 58]
    assert [len(aa(*m)[1]), len(aa(*u)[0])] == [117, 118]
    assert [len(aa(*u)[1]), len(aa(*v)[1])] == [229, 230]
    assert aa(*v)[0] == bb(*v)[0]
    assert [len(bb(*v)[1]), len(bb(*m)[0])] == [228, 229]
    assert bb(*m)[1] == cc(*m)[1]
    assert cc(*m)[0] == dd(*m)[0]
    print(
        "Three local increments and two flights between receipts 59 and 58, less a hold."
    )


def signed(rows):
    a, b = rows[200], rows[207]
    assert [r[:6] for r in (a, b)] == [[False, 0, 1, 1, 113, z] for z in (112, 119)]
    src, dest = zip(*(transfer(row)(21, 8, 20) for row in (a, b)), strict=True)
    assert list(map(receipts, src)) == [59, 58]
    assert [z[:3] for z in dest[0]] == [z[:3] for z in dest[1]]
    assert dest[0][:-1] == dest[1][:-1] and len(dest[0]) == 230
    assert [d[-1][3] for d in dest] == [(37, 38), (37, 36)]
    print(
        "The incoming mark at 8 separates otherwise identical signed receiving prefixes."
    )


def check():
    rows = SQ["grid"]()
    reversal(rows)
    chain(rows)
    signed(rows)
    T["construct"](sum(T["panels"](), []) + rows, "expanded")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

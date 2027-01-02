"""How far can a signed comparison reach before the two exposures diverge?"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "rate_transfer.py"))
D = R["D"]
DIGEST = "524cd66d2fde74619ebc322d0f2f0a3bbd6e9504af5a5c301a29a76c96b2619a"


def decode(words, reverse):
    def entry(u, k):
        # Keep the two collector doors distinct in the raw comparison.
        if k < 3:
            return -D[u][k]
        return R["S"]["SLOTS"][reverse, u][k - 3]

    return {
        u: [entry(u, k) for k in bytes.fromhex(word)]
        for u, word in zip(D, words, strict=True)
    }


def common_past(left, right, reverse):
    # Largest identical raw prefixes. Propagating a cut can shorten other books.
    prefix = []
    for a, b in zip(left, right, strict=True):
        x, y = bytes.fromhex(a), bytes.fromhex(b)
        n = next(
            (i for i, pair in enumerate(zip(x, y)) if pair[0] != pair[1]),
            min(len(x), len(y)),
        )
        prefix.append(x[:n].hex())
    p = decode(prefix, reverse)
    while True:
        paid = Counter((u, -v) for u, s in p.items() for v in s if v < 0)
        changed = False
        for u, s in p.items():
            for i, v in enumerate(s):
                if v > 0:
                    paid[v, u] -= 1
                    if paid[v, u] < 0:
                        p[u] = s[:i]
                        changed = True
                        break
        if not changed:
            return p


def fronts(w, rev):
    # Incoming records from the whole eight-book order, in local receipts.
    to40, to19 = R["ticks"](w, rev, (19, 40))
    at = [dict(to19), {j: i for i, j in to40}]
    n = R["counts"](w)
    return [
        [0] + [m.get(i, 0) for i in range(1, size + 1)]
        for m, size in zip(at, (n[0], n[-1]), strict=True)
    ]


def nesting(f, side, depth):
    lo, hi = (1, 93) if side else (2, 92)
    for _ in range(depth):
        marks = f[728 if side == 0 else 312]
        assert [len(marks[j]) - 1 for j in (side, 1 - side)] == [180, 132]
        lo = next(i for i, m in enumerate(marks[1 - side]) if m >= lo)
        hi = marks[side][hi]
        assert 1 <= lo < hi <= 93
        side = 1 - side
    return lo, hi


def link(books, u, i, v, j):
    # Entries and directed ordinals start at one after clearance.
    assert books[u][i - 1] == -v and books[v][j - 1] == u
    return books[u][:i].count(-v) == books[v][:j].count(u)


def comparison(books, x, rev):
    for leaf, relay, donor in ((19, 8, 3), (40, 23, 10)):
        high = (donor == 3) == (x == 312)
        i = 904 if high else 903
        assert link(books, relay, 560, leaf, 187)
        assert sum(k > 0 for k in books[leaf][:187]) == 94
        assert link(books, donor, i, relay, 559)
        assert books[relay][:559].count(donor) == 203
        assert sum(k > 0 for k in books[donor][:i]) == 295 + high

    # A sample is the last receipt before an issue. No simultaneous intake
    # needs to be split. Identify these cuts retrospectively on the book.
    r = books[8]
    ends = [i for i, (a, b) in enumerate(zip(r, r[1:]), 1) if a > 0 and b < 0]
    assert books[19][::2] == [8] * (len(books[19]) // 2)
    assert all(k <= 0 for k in books[19][1::2])
    assert link(books, 8, 8, 19, 3)
    assert link(books, 19, 184, 8, 549 if rev else 550)
    assert link(books, 19, 76, 8, 225 if rev else 226)
    assert link(books, 8, 332, 19, 111)
    assert [ends[i] for i in (3, 82, 120, 199)] == [
        7,
        226,
        331,
        550,
    ]
    cuts = ends[82:121]
    bits = "".join(str(int(r[i - 2] > 0)) for i in cuts)
    control = "".join(str(int(r[i - 1] == 3)) for i in cuts)
    assert bits == "101000110001010100011000101010001100010"
    assert sum(a != b for a, b in zip(bits, bits[1:])) == 23
    assert control == ("1" * 39 if rev else "".join(str(1 - int(b)) for b in bits))


def check():
    data = R["read"](HERE / "shells/records.json.gz", DIGEST)
    assert [row[0] for row in data] == [
        [r, 0, 0, c, 113, 118] for r, c in product((False, True), (0, 1))
    ]
    for key, *rows in data:
        if key[3]:
            continue
        rev = key[0]
        w = {
            x: words
            for (x, y, h, k, mode), _, words in rows
            if x in (312, 728) and y == 1040 - x and h == k == 0 and mode == -1
        }
        p = common_past(w[312], w[728], rev)
        assert [len(p[u]) for u in D] == [186, 558, 278, 276, 556, 896 + rev, 898, 186]
        f = {}
        for x, words in w.items():
            comparison(decode(words, rev), x, rev)
            f[x] = fronts(words, rev)
        for s in (0, 1):
            assert f[312][s][:96] == f[728][s][:96]
            assert f[312][s][96] != f[728][s][96]
        assert nesting(f, 1, 30) == (45, 49)
        assert nesting(f, 0, 24) == (38, 56)
        # Equal-rate control on the common prefix, using i + opposite mark.
        t = [i + k for i, k in enumerate(f[312][0])]
        assert Q(t[92] - t[2], t[56] - t[38]) == Q(180, 36)
        print("reversed", rev, "common past through 93, witness at 94, peer mark at 96")
    m = Q(15, 11) ** 12
    assert (m - 1) * 38 / 158 > Q(970, 100)
    assert Q(95084, 100) < 23 * m < Q(95085, 100)
    print("23 changes, 38 inside gaps, 158 outside, duration factor", m)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

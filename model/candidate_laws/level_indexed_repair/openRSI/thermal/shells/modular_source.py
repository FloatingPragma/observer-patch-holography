"""Reconstruct two receivers from 10 and check transfer across grant locations."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "two_cuts.py"))
C, W, D, HAND = T["C"], T["W"], T["D"], T["HAND"]
LAB = run_path(str(HERE / "paid_report.py"))
SITES = (3, 10, 8, 21, 38, 23)
ORIGINAL = (0, 115, 116, 312, 520, 662, 663, 728, 1040)
CONTROLS = {
    (520, 463, 48, 0, 7, 2): (177, 150, Q(3989, 8)),
    (520, 472, 39, 8, 0, 1): (174, 150, Q(496)),
    (520, 400, 97, 0, 0, 23): (198, 150, Q(517)),
    (520, 406, 96, 0, 14, 4): (198, 144, Q(2013, 4)),
}
DIGEST = "a9735eed354ea58a238ce686cd5e155a868cef991558a714533ef62410afad2c"
EXTRA = "a16c7237789d7ca3d4e6a1204e1df3a91e59aa953cc705a47c0f8dee3adc9fd1"


def at(book, u, payer, rev):
    return book.count(3 + W["SLOTS"][rev, u].index(payer))


def from_ten(book, rev, g3):
    # Only 10's own book. g3 is a preparation value.
    ell = at(book, 10, 3, rev)
    v = at(book, 10, 23, rev)
    e = book.count(D[10].index(3))
    return 3 * ell - g3 - e, v


def receiver_reports(books, rev):
    def one(u):
        ell = at(books[u], u, 3, rev)
        return ell, sum(k >= 3 for k in books[u]) - ell

    (ell, a), (same, b) = one(8), one(10)
    assert ell == same
    return ell, a, b


def effective(left, right):
    return Q(7, 8) * left + Q(55, 24) * right


def check_readers():
    # Derivative signs by integer powers, no floating-point logarithms.
    C["balance"]()
    for x in range(1041):
        n, i = C["predict"](x)
        assert effective(n[19], n[40]) == n[3]
        f = Q(x * 104, i[3])
        a, b = [Q(3 * n[u], i[3]) - 1 for u in (8, 10)]
        assert a == Q(95, 193) - Q(81, 386) * f
        assert b == Q(216, 193) - Q(495, 386) * f
        assert 0 < a < 1 and 0 < b < Q(3, 2)
        assert (a > b) == (x >= 663) and a != b
        for k in (2, 3):
            lhs = ((k - b) / b) ** 55
            rhs = ((k - a) / a) ** 9
            assert lhs != rhs and (lhs > rhs) == (k == 3 or x >= 116)
    assert effective(96, 216) == 579 and effective(216, 96) == 409
    for left, right, target in CONTROLS.values():
        assert effective(left, right) == target
    assert Q(517 * 4, 2013) == Q(188, 183) > Q(10135, 10000) ** 2


def replay(row, rev, prior, follow=None):
    grants, start, *laps = row
    funds = dict(zip(SITES, grants, strict=True))
    assert len(laps) == 104 and start == [121, 122] and sum(grants) == 1040
    opening = (start, [[0, 0]] * 8, HAND, 1, [u % 2 for u in D])
    books = {u: bytearray() for u in D}
    line = not any(grants[2:])
    if line:
        x = grants[0]
        label, cuts, _ = prior[x]
        assert label == x
        T["replay"](x, rev, [[3, x, 10, 1040 - x], start, *laps[:5]], cuts)
    for j, (words, marks) in enumerate(laps):
        run = W["Replay"](opening, rev, 3, 0, 10, 0)
        run.funds = funds.copy()
        run.stock = {u: funds.get(u, 0) for u in D}
        run.peak = dict.fromkeys(funds, 0)
        run.full = dict.fromkeys(funds, True)
        run.finish()
        assert run.report()[0] == words
        assert run.local() == W["F"]["clip"](marks, opening[0])
        if j:
            assert run.raw == marks
        for u in D:
            books[u].extend(run.words[u])
        if not line or grants[0] == 520:
            assert list(run.hand.values()) == list(HAND)
            assert receiver_reports(run.words, rev)[0] == 338
            assert len(run.words[3]) == 1508
            assert sum(s >= 3 for s in run.words[3]) == 494
            if line:
                assert receiver_reports(run.words, rev) == (338, 130, 156)
            else:
                left, right, _ = CONTROLS[tuple(grants)]
                assert tuple(map(len, marks)) == (left, right)
                assert from_ten(run.words[10], rev, 520) == (left, right)
                assert run.words[8].count(D[8].index(3)) == left
        end = [v + len(m) for v, m in zip(opening[0], marks, strict=True)]
        opening = (
            end,
            run.known.values(),
            run.hand.values(),
            run.lane,
            run.sides.values(),
        )
    assert list(run.hand.values()) == list(HAND)
    forecast = from_ten(books[10], rev, 104 * grants[0])
    assert forecast == tuple(end[i] - start[i] for i in range(2))
    ell, a, b = receiver_reports(books, rev)
    if line:
        n, i = C["predict"](x)
        assert forecast == (n[19], n[40])
        assert (ell * 3, a + ell, b + ell) == (i[3], n[8], n[10])
    assert LAB["verify_block"](W, books, rev) == forecast
    result = None if follow is None else LAB["report"](W, rev, opening, books, follow)
    return books, result


def first(a, b):
    return next(j for j, (u, v) in enumerate(zip(a, b), 1) if u != v)


def check():
    check_readers()
    read = W["R"]["read"]
    panel = read(HERE / "modular_source.json.gz", DIGEST)
    extras = read(HERE / "rate_transfer.json.gz", EXTRA)
    old = read(HERE / "two_cuts.json.gz", T["DIGEST"])
    replies = LAB["read"](W)
    for rev, (key, *base), (extra, *pair), (before, *prior) in zip(
        (False, True), panel, extras, old, strict=True
    ):
        assert key == extra == before == [rev, 0, 0, 0, 113, 118]
        rows = base + pair
        assert len(base) == 11 and len(pair) == 2
        assert [tuple(row[0]) for row in rows] == [
            (x, 1040 - x, 0, 0, 0, 0) for x in ORIGINAL
        ] + list(CONTROLS)
        rk, a1, a2 = replies[int(rev)]
        assert rk == key
        captures = [
            replay(row, rev, prior, follow)
            for row, follow in zip(rows, [None] * 11 + [a1, a2], strict=True)
        ]
        assert captures[-2][1] == captures[-1][1]
        a, b, c, d = [books for books, _ in captures[-4:]]
        assert (
            receiver_reports(a, rev)
            == receiver_reports(b, rev)
            == (338 * 104, 145 * 104, 150 * 104)
        )
        assert a[40] == b[40] and first(a[3], b[3]) == 169 + rev
        assert c[3] == d[3] and len(c[3]) == 104 * 1508
        assert c[19] == d[19]
        assert [row[0][6] for row in pair[0][2:]] == [row[0][6] for row in pair[1][2:]]
        for (i, j), expected in [((9, 10), (8, 3)), ((11, 12), (9, 7))]:
            assert (
                tuple(
                    first(u, v)
                    for u, v in zip(rows[i][2][1], rows[j][2][1], strict=True)
                )
                == expected
            )
        print(
            "priority",
            rev,
            "13 blocks. Same 156832 postings at 3. Squared duration ratio 188/183 required.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

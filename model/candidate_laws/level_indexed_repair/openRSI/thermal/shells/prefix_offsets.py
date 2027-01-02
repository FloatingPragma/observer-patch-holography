"""Exact prefix, two-way timing and shifted-clock checks for PREFIX_OFFSETS.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire_offsets.py"))
B = run_path(str(HERE / "local_bill.py"))
P = run_path(str(HERE / "price.py"))
C = B["P"]
D = C["D"]
DIGEST = "3ba11b41291bf690d759d70555c5cdee659a7306dd7b47584f462a0a0ecc9ac0"


def propagated(words, reports, opening, rev):
    """Rebuild the incoming and retained marks at each signed posting."""
    book = P["B"]["P"]["decode"](words, rev)
    pred, order = P["graph"](book)
    seen = {}
    initial = dict(zip(D, map(tuple, opening[1]), strict=True))
    check = [[], []]
    for u, i in order:
        latest = list(seen[u, i - 1] if i > 1 else initial[u])
        v = book[u][i - 1]
        if v > 0:
            src = pred[u, i][-1]
            assert src[0] == v
            latest = list(map(max, seen[src], latest))
            if u in (19, 40):
                k = int(u == 40)
                check[k].append(latest[1 - k])
                latest[k] = opening[0][k] + len(check[k])
        seen[u, i] = tuple(latest)
    assert reports == check
    return {
        u: [
            (v, seen[pred[u, i][-1]] if v > 0 else None, seen[u, i])
            for i, v in enumerate(book[u], 1)
        ]
        for u in D
    }


def repeat(history, ends):
    # At each stop, include the past 402 postings and the following 18.
    windows = []
    for k in range(3):
        stop = 408 + 18 * k
        assert stop in ends and stop + 18 in ends

        def relative(pair):
            return None if pair is None else tuple(x - 6 * k for x in pair)

        assert relative(history[stop - 403][2]) == (120, 123)
        assert relative(history[stop - 1][2]) == (255, 258)
        windows.append(
            [
                (v, relative(raw), relative(retained), j in ends)
                for j, (v, raw, retained) in enumerate(
                    history[stop - 402 : stop + 18], stop - 401
                )
            ]
        )
    assert len(windows[0]) == 420 and windows[0] == windows[1] == windows[2]


def rounds(row, opening, rev):
    grant, words, marks = row
    history = propagated(words, marks, opening, rev)
    b = B["start"](opening, rev, grant)
    ends = {u: set() for u in (21, 38)}
    while any(b.stock.values()):
        old = {u: len(b.words[u]) for u in ends}
        b.step()
        for u in ends:
            w = b.words[u]
            if len(w) > old[u] and w[-1] >= 3:
                ends[u].add(len(w))
                if u == 38 and len(w) in (6, 24, 42, 408, 426, 444, 462):
                    assert b.stock[u] == 2 and b.hand[u] == 1
                    assert tuple(b.known[u]) == history[u][len(w) - 1][2]
    assert b.report() == (words, marks)
    repeat(history[38], ends[38])
    a, z = ([v for v, _, _ in history[u]] for u in (21, 38))
    for i in range(77):
        j = 6 * i
        assert {j + 3, j + 6} <= ends[21] and j + 6 in ends[38]
        assert a[j + 3] == -38 and z[j + 6] == -21
        assert sorted(z[j + 4 : j + 6]) == [21, 23]
        assert sorted(a[j + 4 : j + 6]) == [8, 38]
        assert a[: j + 4].count(-38) == z[: j + 6].count(21) == i + 1
        assert z[: j + 7].count(-21) == a[: j + 6].count(38) == i + 1
        for w, k, n in ((a, 3, 2), (z, 6, 4), (a, 6, 4)):
            assert sum(v > 0 for v in w[: j + k]) == 3 * i + n
    f, g = marks
    assert f.index(123) == 3 and f.index(276) == 155
    for i in range(13):
        assert g.index(121 + 2 + 12 * i) == 6 + 12 * i
        assert f.index(122 + 7 + 12 * i) == 9 + 12 * i
    return {u: history[u][:464] for u in (21, 38)}


def ratios():
    # On the two original prefix comparisons solve -23x+3y=3x-23y=936.
    shift = -Q(936, 20)
    assert shift == -Q(234, 5) and 36 + shift < 0 < 72 + shift

    def change(a, x):
        left, right = 36 + 6 * a // 13, 276 - 6 * a // 13
        return Q((right + 276 + x) * (left + x), (left + 36 + x) * (right + x))

    assert change(78, shift) == 1 and change(78, 0) == Q(43, 30)
    assert change(130, shift) == Q(15211, 10011)
    assert (264 + shift) / (192 + shift) == Q(181, 121)
    for x, q, r, bound, gap in (
        (shift, Q(321, 121), Q(271, 171), 79434807, 9247799),
        (Q(0), Q(9, 4), Q(31, 21), 5351075, 584664),
    ):
        assert change(260, x) == q == (432 + x) / (192 + x)
        assert r == (558 + 3 * x / 2) / (378 + 3 * x / 2)
        assert r**3 > 3
        assert bound < 2 * r**38 - 1 < bound + 1
        assert gap < (r - 1) * r**36 < gap + 1
    assert 696 < 2 * Q(321, 121) ** 6 - 1 < 697


def check():
    A["forecast"]()
    ratios()
    short, original, extra, bills = (
        C["READ"](HERE / (name + ".json.gz"), d)
        for name, d in (
            ("prefix_offsets", DIGEST),
            ("crossed", C["DIGESTS"]["crossed"]),
            ("crossed_extra", C["DIGESTS"]["crossed_extra"]),
            ("local_bill", B["DIGEST"]),
        )
    )
    for rev, (key, lo, rows), (key2, start, old), (tail, _), (key3, opening, _) in zip(
        (False, True), short, original, extra, bills, strict=True
    ):
        assert key == key2 == key3 == [rev, 0, 0, 0, 113, 118]
        assert lo == start == opening[0] == [121, 122]
        large = {tuple(row[0]): row for row in old[:-1]}
        assert rows[3] == old[-1] and rows[17] == tail[0]
        for a, row in zip(range(0, 521, 26), rows, strict=True):
            grant, words, marks = row
            assert grant == [0, 0, a, 520 - a]
            b = B["start"](opening, rev, grant).finish()
            assert (
                b.report() == (words, marks)
                and tuple(b.hand.values()) == C["S"]["C"]["HAND"]
            )
            left, right = 36 + 6 * a // 13, 276 - 6 * a // 13
            assert tuple(map(len, marks)) == (left, right)
            for add in [0, 520] if a == 260 else [0 if a < 260 else 520]:
                _, other, reports = large[0, 0, a + add, 1040 - a - add]
                assert tuple(map(len, reports)) == (
                    left + 36 + 6 * add // 13,
                    right + 276 - 6 * add // 13,
                )
                for u, m, n in zip((19, 40), marks, reports, strict=True):
                    assert C["S"]["event"](other, u).startswith(
                        C["S"]["event"](words, u)
                    )
                    assert n[: len(m)] == m
            if a in (78, 442):
                propagated(words, marks, opening, rev)
                propagated(other, reports, opening, rev)
                last = (71, 235) if a == 78 else (230, 72)
                assert marks[1].index(123) == 6
                assert marks[1].index(121 + last[0]) == last[1] - 1
        center = rounds(rows[10], opening, rev)
        for a in (260, 780):
            long = large[0, 0, a, 1040 - a]
            assert rounds(long, opening, rev) == center
            assert tuple(
                sum(x >= 3 for x in C["S"]["event"](long[1], u)) for u in (21, 38)
            ) == ((378, 558) if a == 260 else (558, 378))
        print(
            "Reversed",
            rev,
            "22 prefix comparisons, 13 endpoint rounds, 77 direct rounds",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

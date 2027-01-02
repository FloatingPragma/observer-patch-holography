"""Clock residue fits and duplicated reports at 381 and 1360 on donor 2124."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "triad_cycles.py"))
X, Y, GAPS = W["X"], W["Y"], W["GAPS"]
# Reporter mark increased at (pulse, transfer, local credit).
LAST = {X: (3, 26, 4498), Y: (2, 155, 8083)}
# Slot 8 has this writer credit at each end, by priority. No other page.
PAGES = {
    381: (224, 224),
    1360: (460, 461),
    320: (199, 199),
    434: (230, 230),
    444: (242, 243),
    1247: (458, 457),
    1473: (409, 409),
    1481: (518, 518),
}
BEFORE, AFTER = [642, 548], [645, 551]


def observed(paths, book, links):
    def credit(u, j, i):
        assert paths[j - 1][i] == u
        return (
            sum(book[u][3:])
            + sum(p.count(u) for p in paths[: j - 1])
            + paths[j - 1][: i + 1].count(u)
        )

    assert [sum(book[u][3:]) for u in (0, 5)] == BEFORE
    assert [paths[0].count(u) for u in (0, 5)] == [3, 3]
    assert all(u not in p for p in paths[1:] for u in (0, 5))
    assert set(PAGES) == {X, Y, *links[X], *links[Y]}
    assert [len(paths[j - 1]) for j in (16, 23)] == [1490, 1595]
    for u, (j, i, c) in LAST.items():
        assert credit(u, j, i) == c and paths[j - 1].index(u) == i

    for (j, u), row in GAPS.items():
        assert tuple(i for i, v in enumerate(paths[j - 1]) if v == u) == row
        start = (4516 if u == X else 8098) + (0 if j == 16 else 7 if u == X else 10)
        for k, i in enumerate(row):
            assert credit(u, j, i) == start + k
        print(
            j,
            u,
            "opening credit",
            start,
            "last report age in postings",
            2 * (start - LAST[u][-1]),
        )

    for u, pairs in [
        (X, [(574, 286, 2), (318, 288, 3)]),
        (Y, [(939, 159, 2), (283, 653, 3)]),
    ]:
        tape = []
        index = {}
        counts = {(u, v): book[u][i] for i, v in enumerate(links[u])}
        counts.update({(v, u): book[v][links[v].index(u)] for v in links[u]})
        for j, path in enumerate(paths, 1):
            for i, v in enumerate(path):
                if v != u:
                    continue
                index[j, i] = len(tape)
                for a, b in [(path[i - 1], u), (u, path[i + 1])]:
                    counts[a, b] += 1
                    tape.append(((a, b, PAGES[a]), counts[a, b], j))

        def word(j, i, earlier=0):
            cut = index[j, i]
            row = tape[cut - earlier : cut + 3]
            assert len(row) == earlier + 3 and min(j for _, _, j in row) > 4
            return tuple(key for key, _, _ in row), tuple(n for _, n, _ in row)

        # A contact repeats exactly three receipts later. All three
        # directed ordinals advance by one per repetition.
        gaps = {credit(u, j, i): word(j, i) for j in (16, 23) for i in GAPS[j, u][:-1]}
        for c, (w, n) in gaps.items():
            for e, (z, m) in gaps.items():
                assert (w == z) == (w[0] == z[0]) == ((e - c) % 3 == 0)
                if w == z:
                    assert all(3 * (b - a) == e - c for a, b in zip(n, m, strict=True))
        for a, b, delta in pairs:
            assert credit(u, 23, b) - credit(u, 16, a) == 3 * delta
            depth = 21 if delta == 2 else 19
            w, n = word(16, a, depth)
            z, m = word(23, b, depth)
            assert w == z and all(k - h == delta for h, k in zip(n, m, strict=True))
            print(
                "station", u, "pulse 16 position", a, "ordinals", n[-3:], "to", m[-3:]
            )
        if u == Y:
            # At twenty earlier postings L16 and L23 have different
            # directed contacts. L16 and J23 are singleton classes
            # when numbers are retained modulo three.
            keys = {}
            for j in (16, 23):
                for i in GAPS[j, Y][:-1]:
                    row, n = word(j, i, 20)
                    keys[credit(u, j, i) - 8098] = row, tuple(k % 3 for k in n)
            assert keys[5][0] != keys[14][0]
            for e in (5, 12):
                assert list(keys.values()).count(keys[e]) == 1
    # The four enclosing intervals used to derive the inequalities.
    x, y = GAPS[16, X], GAPS[16, Y]
    assert y[5] < x[0] < x[2] < y[6] < y[8] < x[3]
    x, y = GAPS[23, X], GAPS[23, Y]
    assert y[2] < x[0] < x[2] < y[3] < y[5] < x[3]


def fit(d, root, excess):
    t = root**2
    q = max(root, 1 / root)
    threshold = 2 * q
    if d in (4, 5, 6, 8, 9):
        threshold = max(threshold, 1 / (q - 1))
    contrast = threshold + excess
    x = [contrast if i % d in (2 % d, 9 % d) else Q(1) for i in range(12)]
    y = [(contrast if i % d in (5 % d, 12 % d) else Q(1)) / root for i in range(15)]
    assert min(*x, *y) > 0
    for gaps in (x[:3] + x[7:], y[:8] + y[10:]):
        assert max(gaps) / min(gaps) == contrast
    dates_check(t, x, y)
    if d in (5, 6):
        assert t > ((x[7] + x[8]) / x[2]) * ((y[6] + y[7]) / y[12])
    if d in (4, 8, 9):
        assert 1 / t > ((x[0] + x[1]) / x[9]) * ((y[13] + y[14]) / y[5])


def dates_check(t, x, y):
    for j, ix, iy, mid, rate in [(16, 0, 0, 6, Q(1)), (23, 7, 10, 3, t)]:
        a, b = GAPS[j, X], GAPS[j, Y]
        dx = x[ix : ix + len(a) - 1]
        dy = [rate * q for q in y[iy : iy + len(b) - 1]]
        eps = min(dy[mid - 1] - sum(dx[:2]), dx[2] - sum(dy[mid:])) / 2
        assert eps > 0
        dates = [(p, sum(dx[:k]) - sum(dx[:2])) for k, p in enumerate(a)]
        dates.extend((p, eps + sum(dy[:k]) - sum(dy[:mid])) for k, p in enumerate(b))
        order = [v for _, v in sorted(dates)]
        assert all(a < b for a, b in zip(order, order[1:]))


def classes():
    # Twenty prior postings plus each ordinal modulo three.
    for t in [Q(1, 10**6), Q(1), Q(10**6)]:
        x = [{0: 2 * t + 1, 2: Q(3)}.get(i % 9, Q(1)) for i in range(12)]
        y = [Q(1)] * 15
        y[5], y[12] = 2 * t + 3, 3 / t
        dates_check(t, x, y)

    for d in range(1, 13):
        # Left operand in each inequality, followed by right operands
        # in the other pulse which could force a strict rate direction.
        def aliases(i, j, k):
            return i % d in (j % d, k % d)

        impossible = aliases(5, 6, 7) and aliases(2, 0, 1)
        increase = aliases(2, 7, 8) and aliases(12, 6, 7)
        decrease = aliases(9, 0, 1) and aliases(5, 13, 14)
        assert (impossible or (increase and decrease)) == (d <= 3)
        if d <= 3:
            continue
        assert increase == (d in (5, 6)) and decrease == (d in (4, 8, 9))
        for root in [Q(1, 10**6), Q(999, 1000), Q(1), Q(1001, 1000), Q(10**6)]:
            if (increase and root <= 1) or (decrease and root >= 1):
                continue
            for excess in [Q(1, 10**6), Q(1)]:
                fit(d, root, excess)
    assert (1 + 1 / Q(20049, 100)) ** 2 > Q(101, 100)
    print("Strict receipt orders checked for the representative duration tables.")


def native(paths, links, book):
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    for flip in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=flip)
        assert a.bea == 5 and all(list(a.near[u]) == v for u, v in links.items())
        for back in (False, True):
            clean = Settlement(a).advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            b = reserve(clean, {2124: 8192, 843: 23})

            def pay(z=(), limit=-1):
                advance_reserved(b, z, limit=limit, reverse=back)

            pay({2124: 8192})
            assert b.settled and b.credit[[0, 5, X, Y]].tolist() == BEFORE + [
                4493,
                8077,
            ]
            assert all(b.sent[u].tolist() == book[u][:3] for u in PAGES)
            for j, path in enumerate(paths, 1):
                start = b.credit + b.debit
                if j >= 3:
                    assert b.known[843].tolist() == AFTER and b.mask[843] == 31
                if j in (2, 3):
                    u = Y if j == 2 else X
                    n, i, c = LAST[u]
                    assert n == j
                    pay([843], int(b.progress[0] % 2 == 0) + i - 1)
                    assert b.known[u].tolist() == BEFORE and b.credit[u] == c - 1
                    pay(limit=1)
                    assert b.known[u].tolist() == AFTER and b.credit[u] == c
                    pay()
                else:
                    pay([843])
                assert b.settled and chain(b, start) == path
                assert b.credit[[0, 5]].tolist() == AFTER
                if j >= 4:
                    for u, stamps in PAGES.items():
                        page = [0] * 10
                        page[8] = (stamps[flip] << 32) | (u + 1)
                        assert b.page[u].tolist() == page
                if j in (16, 23):
                    for u in set(path):
                        assert all(
                            int(byte) >> 3 == 31 for byte in b.words(u)[start[u] :]
                        )
            assert not b.remaining
            print("Native marks, pages, signed paths checked", flip, back)


def check(verify=False):
    paths = dict(
        W["load"](
            "receiver_843.json.gz",
            "2d2756458b82c92cbca7a0caaf6a4c57965df3463c1a6e91d1f44d775ea04649",
        )
    )[2124]
    links, books, _ = run_path(str(HERE / "radial.py"))["pair_data"]()
    observed(paths, books[1], links)
    classes()
    if verify:
        native(paths, links, books[1])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit(
            "Enable assertions. --native also checks the original service."
        )
    check(bool(sys.argv[1:]))

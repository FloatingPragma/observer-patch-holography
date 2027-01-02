"""Test a common period against signed orders on both routes. See BILL_PULSES.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path
from collections import Counter

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE / "local_bill.py"))
P = B["P"]
PAST = run_path(str(HERE / "two_returns.py"))["past"]
PATHS = ((19, 8, 3, 10, 23, 40), (19, 8, 21, 38, 23, 40))

# One possible date for each receipt phase, indexed from receipt one.
# These are fitted on the common prefix, then tested on a different exposure.
STRICT = {
    19: (44, 104, 164, 224, 284, 344),
    40: (0, 60, 120, 180, 240, 300),
    8: (60, 106, 169, 223, 286, 313, 340, 393),
    23: (1, 64, 118, 181, 208, 235, 287, 314),
    3: (8, 32, 88, 144, 168, 224, 261, 285, 341),
    21: (32, 88, 144, 168, 224, 261, 285, 341, 368),
    10: (7, 63, 119, 143, 180, 236, 260, 286, 342),
    38: (7, 63, 119, 143, 180, 236, 260, 286, 342),
}
WEAK = {
    19: (110, 266, 422, 578, 734, 890),
    40: (0, 156, 312, 468, 624, 780),
    8: (154, 272, 434, 578, 740, 812, 884, 1018),
    23: (0, 162, 306, 468, 540, 612, 740, 812),
    3: (18, 82, 226, 370, 434, 578, 676, 740, 884),
    21: (82, 226, 370, 434, 578, 676, 740, 884, 954),
    10: (18, 162, 306, 370, 468, 612, 676, 740, 884),
    38: (18, 162, 306, 370, 468, 612, 676, 740, 884),
}


# Independent refit to the entire reversed book.
REVERSED = {
    19: (35, 167, 299, 431, 563, 695),
    40: (0, 132, 264, 396, 528, 660),
    8: (102, 168, 302, 430, 592, 628, 684, 826),
    23: (1, 93, 235, 397, 433, 525, 687, 723),
    3: (69, 101, 133, 269, 301, 431, 559, 683, 827),
    21: (33, 125, 269, 301, 431, 559, 591, 685, 793),
    10: (68, 100, 236, 268, 382, 526, 558, 688, 828),
    38: (0, 92, 236, 268, 382, 526, 558, 686, 724),
}
LIMIT = {
    19: (212, 728, 1244, 1760, 2276, 2792),
    40: (20, 536, 1052, 1568, 2084, 2600),
    8: (432, 728, 1244, 1760, 2372, 2534, 2696, 3240),
    23: (20, 412, 956, 1568, 1730, 2084, 2696, 2858),
    3: (288, 432, 576, 1100, 1244, 1760, 2228, 2696, 3240),
    21: (144, 556, 1100, 1244, 1760, 2228, 2372, 2696, 3096),
    10: (288, 432, 956, 1100, 1540, 2084, 2228, 2696, 3240),
    38: (0, 412, 956, 1100, 1540, 2084, 2228, 2696, 2858),
}


def date(table, period, u, i):
    q, j = divmod(i - 1, len(table[u]))
    return period * q + table[u][j]


def gaps(table, period, epsilon):
    errors = []
    for u, row in table.items():
        for a, b in zip(row, row[1:] + (row[0] + period,), strict=True):
            error = abs(Q((b - a) * len(row), period) - 1)
            if u in (19, 40):
                assert not error
            errors.append(error)
    assert max(errors) == epsilon


def orders(book):
    # Strip each issue down to its latest preceding receipt. Re-insert issues
    # in local order with a small positive step in the strict example.
    sent = {}
    clocks = {}
    for u, row in book.items():
        paid = Counter()
        n = 0
        for j, v in enumerate(row, 1):
            if v > 0:
                n += 1
                step = 0
            elif n:
                step += 1
            else:
                step = j
            clocks[u, j] = (n, step)
            if -v in book:
                paid[-v] += 1
                sent[u, -v, paid[-v]] = n, step
    edges = []
    for v, row in book.items():
        received = Counter()
        for j, u in enumerate(row, 1):
            if u > 0:
                received[u] += 1
                k, step = sent.pop((u, v, received[u]))
                if k:
                    edges.append((u, k, v, clocks[v, j][0], step))
    assert not sent
    return clocks, edges


def valid(edge, table, period):
    u, i, v, j, _ = edge
    return date(table, period, v, j) - date(table, period, u, i)


def track(book, latest, clocks, raw, n, rev):
    for arm, path in enumerate(PATHS):
        previous = old = None
        for k in range(n):
            source = 2 + 6 * k
            pos = 2 * source - 1
            periods = []
            steps = []
            wait = []
            for u, v in zip(path, path[1:]):
                out = book[u].index(-v, pos) + 1
                ticket = book[u][:out].count(-v)
                received = [i for i, r in enumerate(book[v], 1) if r == u][ticket - 1]
                assert latest[u, out][0] == latest[v, received][0] == source
                t = clocks[u, pos][0]
                periods.append(t)
                steps.append(clocks[u, out][1])
                wait.append(clocks[u, out][0] - t)
                pos = received
            target = clocks[40, pos][0]
            assert raw.index(121 + source) + 1 == target == 7 + 6 * k
            periods.append(target)
            assert wait == [0, 0, 2 - rev, 2 - rev, int(arm == rev)]
            if previous:
                assert steps == old
                assert [b - a for a, b in zip(previous, periods, strict=True)] == [
                    6,
                    8,
                    9,
                    9,
                    8,
                    6,
                ]
            previous = periods
            old = steps


def service(key, op, rows):
    other = HERE.parents[2] / "openwave/anchor_test/full_opening/exits/rhythm/nineteen"
    rev = key[0]
    header, panel = P["READ"](
        other / "prefixes.json.gz",
        "071da32065d4a16965b795c750a487e6db4164f57498e31623f88c51b2443435",
    )[int(rev)]
    assert key == header
    for g in ([4, 476, 1, 559], [6, 854, 1, 179]):
        _, plain, r = next(x for x in rows if x[0] == g)
        _, early, late = next(x for x in panel if x[0] == g)
        for q in (0, 4, 1):
            b = B["start"](op, rev, g)
            if q:
                cut, short = early if q == 4 else late
                while len(b.words[19]) < (1 if q == 4 else 2):
                    b.step()
                assert b.report()[0] == cut
                b.stock[19] += q
                for _ in range(10):
                    if b.report()[0] == short:
                        break
                    b.step()
                assert b.report()[0] == short
                words = short
            else:
                assert b.finish().report() == (plain, r)
                words = plain
            book, _ = PAST(words, rev)
            _, edges = orders(book)
            # Native prefixes end at different local readings.
            assert any(
                u == 19 and i >= 1 and v == 8 and j <= 4 for u, i, v, j, _ in edges
            )
            if q == 4:
                assert any(
                    u == 8 and i >= 3 and v == 3 and j <= 3 for u, i, v, j, _ in edges
                )
            if q == 0:
                assert any(
                    u == 3 and i >= 3 and v == 8 and j <= 3 for u, i, v, j, _ in edges
                )
            assert g[2] == 1 and (g[0] + g[1] // 3) // 3 >= 54
            # Beyond the prefix use only a deduction on the service.
            full, _ = PAST(b.finish().report()[0], rev)
            _, edges = orders(full)
            assert any(
                u == 8 and i >= 54 and v == 19 and j == 19 for u, i, v, j, _ in edges
            )


def check():
    for table, period, deviation in (
        (STRICT, 360, Q(2, 5)),
        (WEAK, 936, Q(5, 13)),
        (REVERSED, 792, Q(7, 11)),
        (LIMIT, 3096, Q(25, 43)),
    ):
        gaps(table, period, deviation)
        for path in PATHS:
            assert [len(table[u]) for u in path] == [6, 8, 9, 9, 8, 6]
    prefix = P["READ"](HERE / "bill_fork.json.gz", B["DEFERRED"])
    panel = P["READ"](HERE / "crossed.json.gz", P["DIGESTS"]["crossed"])
    for rev, (key, op, t), (other, st, rows) in zip(
        (False, True), prefix, panel, strict=True
    ):
        assert key == other == [rev, 0, 0, 0, 113, 118] and op[0] == st
        service(key, op, rows)
        words, marks = t[1][0]
        book, latest = PAST(words, rev)
        clocks, edges = orders(book)
        track(book, latest, clocks, marks[1], 14, rev)
        assert len(edges) == 977
        assert all(
            valid(e, STRICT, 360) > 0 and valid(e, WEAK, 936) >= 0 for e in edges
        )
        u, i = (21, 7) if rev else (3, 8)
        assert {(u, i, 8, 5), (8, 7, u, i + 1)} <= {e[:4] for e in edges}

        _, w, r = next(x for x in rows if x[0] == [0, 0, 520, 520])
        book, latest = PAST(w, rev)
        clocks, edges = orders(book)
        assert len(edges) == 3322
        track(book, latest, clocks, r[1], 51, rev)
        bad = {e[:4] for e in edges if valid(e, STRICT, 360) <= 0}
        assert bad == {
            (21, 467, 38, 467),
            (23, 415, 10, 467),
            (8, 414, 3, 467),
            (8, 416, 3, 468),
        }
        assert {e[:4] for e in edges if valid(e, WEAK, 936) < 0} == bad - {
            (23, 415, 10, 467)
        }
        for _, _, v, j in bad:
            pos = next(k for k in range(1, len(book[v]) + 1) if clocks[v, k] == (j, 0))
            assert latest[v, pos][1] == 310
        pairs = {e[:4] for e in edges}
        if rev:
            assert {
                (38, 8, 23, 7),
                (23, 6, 38, 6),
                (38, 7, 21, 6),
                (21, 7, 8, 5),
                (8, 7, 21, 8),
                (21, 467, 38, 467),
            } <= pairs
            assert 467 - 8 == 51 * 9
            assert all(
                valid(e, REVERSED, 792) > 0 and valid(e, LIMIT, 3096) >= 0
                for e in edges
            )
        else:
            assert {(3, 8, 8, 5), (8, 414, 3, 467)} <= pairs
            assert 467 - 8 == 51 * 9 and 414 - 5 == 51 * 8 + 1
        print(
            "Reversed",
            rev,
            "14 reports then 51 on the longer purchase, four failed orders at the tail.",
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()

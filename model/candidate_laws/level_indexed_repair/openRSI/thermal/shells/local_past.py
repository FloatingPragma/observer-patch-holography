"""Matched payment cuts for the 28 archived trials. Run python3 -IBS local_past.py."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE / "common_window.py"))
C, A = W["C"], W["A"]
T = A["T"]
past = run_path(str(HERE / "ingress.py"))["past"]


def trials():
    grants = C["read"](HERE / "external.json.gz", C["EXT"]["DIGEST"])
    for plain, late in zip(A["read"](), grants, strict=True):
        assert plain[:2] == late[:2]
        key, opening = plain[:2]
        assert key[1:] == [0, 0, 1, 113, 118] and opening[0] == [121, 122]
        for n in (40, 60):
            for cut, arm in [*C["CUTS"].items(), (0, "X")]:
                if cut in (None, 0):
                    (record,) = [
                        (w, m)
                        for menu, w, m in plain[2:]
                        if menu == [21, n, 38, n, 10, int(cut == 0)]
                    ]
                else:
                    (record,) = [
                        (w, m) for a, b, _, w, m in late[2:] if (a, b) == (n, cut)
                    ]
                yield key[0], n, arm, opening, *record


def compare(rev, n, arm, opening, words, raw):
    books = T["P"]["decode"](words, rev)
    arcs = T["predecessors"](books)
    links = {(p, q) for q, row in arcs.items() for p in row if p[0] != q[0]}
    book = books[23]
    ends = [0] + [
        i
        for i in range(1, len(book) + 1)
        if i == len(book) or (book[i - 1] > 0) != (book[i] > 0)
    ]
    points = {j: (23, ends[j]) for j in range(17, 44)}
    histories = {j: past(arcs, p) for j, p in points.items()}
    see = {j: tuple(book[i - 2 : i]) for j, (_, i) in points.items()}
    receipts = {
        u: [(u, i) for i, v in enumerate(books[u], 1) if v > 0] for u in (19, 40)
    }

    # Carry both actual counters, including marks preceding the cut.
    known = dict(zip(books, opening[1], strict=True))
    marks = {}
    ticks = {u: 0 for u in (19, 40)}
    for u, i in TopologicalSorter(arcs).static_order():
        a, b = known[u]
        if books[u][i - 1] > 0:
            sender = arcs[u, i][-1]
            x, y = marks[sender]
            a, b = max(a, x), max(b, y)
            if u in ticks:
                j = ticks[u]
                ticks[u] += 1
                if u == 19:
                    assert b == raw[0][j]
                    a = 121 + j + 1
                else:
                    assert a == raw[1][j]
                    b = 122 + j + 1
        known[u] = marks[u, i] = (a, b)
    assert list(ticks.values()) == list(map(len, raw))

    # Index the first ends with a changed pair at 23.
    advances = {
        j: marks[p]
        for j, p in points.items()
        if j == 17 or marks[p] != marks[points[j - 1]]
    }
    changes = {17: (123, 126), 25: (126, 126)}
    if arm in "EM":
        changes.update(
            {27 if arm == "E" else 29: (126, 128), 39: (126, 131), 41: (129, 131)}
        )
    elif arm == "L":
        changes.update({31: (126, 129), 39: (126, 131), 41: (129, 131)})
    else:
        changes.update(
            {
                29 if arm == "X" else 31: (126, 129),
                37 if arm == "X" else 41: (129, 129),
                43: (129, 132),
            }
        )
    assert advances == changes

    def inside(start, end, ranges, station_intervals):
        block = histories[end] - histories[start]
        assert block == {(u, k) for u, lo, hi in ranges for k in range(lo, hi + 1)}
        assert len({see[j] for j in range(start, end + 1)}) == end - start + 1
        assert all(x in block for x, y in links if y in block)
        # A local predecessor across this boundary is still required.
        targets = block | {points[start]}
        earliest = [q for q in targets if all(p not in targets for p in arcs[q])]
        for u, lo, hi in station_intervals:
            origin, finish = receipts[u][lo - 1], receipts[u][hi - 1]
            assert all(origin in past(arcs, p) and p != origin for p in earliest)
            assert points[end] in past(arcs, finish)
        return block

    def four_stops(start, spans, intervals, expected, issued, threshold):
        block = inside(start, start + 3, spans, intervals)
        incoming = [(p, q) for p, q in links if q in block and q[0] == 23]
        assert incoming == [expected]
        payer, arrival = expected
        assert marks[payer] == marks[arrival] == marks[points[start]]
        assert sum(p in block and q in block for p, q in links) == (
            4 if start == 21 else 3
        )
        assert sum(books[v][i - 1] == 0 for v, i in block) == 2
        assert sum(p in block and q not in block for p, q in links) == len(block) - (
            10 if start == 21 else 8
        )
        assert not any(points[start] in past(arcs, p) for p in block if p[0] == 21)
        # Deposits and signed prefixes at the committed cut suffice for
        # the next visits of the two donors. At 23 keep the first answer.
        early = start == 21
        for u, cut, reserve in (
            (21, 45 if early else 72, 15 if early else 24),
            (38, 47 if early else 74, 19 if early else 28),
        ):
            seq = books[u][:cut]
            balance = n + sum(1 if v > 0 else -1 for v in seq)
            assert balance == n - reserve >= 3
            assert sum(v <= 0 for v in seq) == 3 * ((start + int(u == 38)) // 2)
        assert books[21][44 if early else 71] == 38
        assert books[38][46 if early else 73] == -21
        prefix = book[: ends[start]]
        m = 2 * sum(v > 0 for v in prefix) - len(prefix)
        assert m == 1 + int(early and arm != "X")
        assert book[ends[start] : ends[start + 1]] == (
            [-10, -38] if m == 2 else [-38] if early else [-10]
        )
        # 40 receives only from 23 and clears each intake by its next visit.
        assert prefix.count(-40) == issued
        hand = opening[2][list(books).index(40)]
        assert A["D"][40] == (0, 0, 23)
        count = issued + int(start == 33 and arm in "EML")
        assert 1 + (2 - hand - count) % 3 == threshold
        assert all(v == 23 for v in books[40] if v > 0)
        # One or two receipts leave 23 with exactly that many issues next.
        assert ends[start + 2] - ends[start + 1] == 1
        assert book[ends[start + 1]] == 38
        assert ends[start + 3] - ends[start + 2] == 1

    initial = (
        ((-10, 38), (38, -38))
        if arm == "X"
        else (((38, 10) if rev else (10, 38)), (-10, -38))
    )
    assert tuple(see[j] for j in range(21, 25)) == (*initial, (-38, 38), (38, -40))
    assert ends[21] == 28 + int(arm == "X") and ends[24] == 32
    four_stops(
        21,
        [(21, 44, 47), (38, 47, 51), (23, ends[21] + 1, 32)],
        [(40, 4, 6)],
        ((38, 51), (23, 31)),
        5,
        2,
    )
    assert raw[1][3:6] == [123] * 3
    last = ((-40, 38), (38, -10), (-10, 38), (38, -38))
    assert tuple(see[j] for j in (33, 34)) == last[:2]
    if arm != "X":
        assert tuple(see[j] for j in range(33, 37)) == last
        assert ends[33:37] == [45, 46, 47, 48]
        four_stops(
            33,
            [(21, 71, 74), (38, 74, 77), (23, 46, 48)],
            [(19, 5, 10), (40, 4, 9)],
            ((38, 77), (23, 47)),
            8,
            2 if arm == "O" else 1,
        )
        assert raw[0][4] == 126 and raw[0][9] == (129 if arm == "O" else 131)
        assert raw[1][8] == 126
    else:
        assert ends[33:37] == [45, 46, 48, 50]
        assert ((10, 24), (23, 48 if rev else 47)) in links
        assert see[35] == ((38, 10) if rev else (10, 38)) and see[36] == (-38, -40)
        block = histories[36] - histories[33]
        assert {(p, q) for p, q in links if p not in block and q in block} == {
            ((8, 36), (3, 17)),
            ((23, 35), (10, 18)),
            ((23, 41), (10, 20)),
        }
    if arm in "EM":
        assert ends[29] == (40 if arm == "E" else 39)
        inside(
            29,
            36,
            [(8, 37, 40), (21, 62, 74), (38, 65, 77), (23, ends[29] + 1, 48)],
            [(19, 5, 10), (40, 4, 9)],
        )

    # Check every interval with at least four consecutive ends in 17..43.
    candidates = set()
    for start in range(17, 41):
        boundary = {
            q for p, q in links if p in histories[start] and q not in histories[start]
        }
        for end in range(start + 3, 44):
            if histories[end] & boundary:
                break
            candidates.add((start, end))
    return candidates


def check():
    cases = [compare(*record) for record in trials()]
    assert len(cases) == 28
    assert set.intersection(*cases) == {(21, 24)}
    print(
        "28 trials, one common interval of at least four ends with no incoming payment."
    )
    print(
        "24 checks of ends 33 to 36. 16 checks of the eight distinct answers at ends 29 to 36."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

"""Replay every paid contact from the catch prices and read two local events at Y."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
arrival = run_path(str(HERE.parent / "read.py"))
book = arrival["prior"]["book"]
Y, sources = arrival["Y"], arrival["SOURCES"]
Q, B = arrival["Q"], arrival["B"]
contacts, working = arrival["contacts"], arrival["working"]


def replay(cuts, price, reverse, batch, vacant=None):
    # Arrival's reader checks the complete prices. After capture every station
    # has at most one resident. The first quoted task then costs 2 - residents.
    held, door = Counter(), Counter()
    for u, rows in price.items():
        cost, side = rows[0][:2]
        assert cost in (1, 2)
        held[int(u)], door[int(u)] = 2 - cost, side
    assert held[Y] == 1 and sum(held.values()) == 29
    if vacant is not None:
        assert held[vacant] == 1
        held[vacant] = 0
    held[Y] += batch
    lane = Y % 2
    for cut in cuts:
        # The native service alternates payer lanes. The archive omits
        # empty halves. Skip an idle lane only if the other lane can pay.
        active = [u for u, n in held.items() if n > 1]
        assert active
        if not any(u % 2 == lane for u in active):
            lane ^= 1
        payments, incoming = defaultdict(list), defaultdict(list)
        for u in active:
            if u % 2 != lane:
                continue
            for _ in range(min(3, held[u] - 1)):
                k = door[u]
                v = contacts(u)[k]
                assert working(v) and v % 2 != lane
                payments[u].append(k)
                incoming[v].append(u)
                held[u] -= 1
                door[u] = (k + 1) % 3
                b = B.get(u, (0, 0, 0))
                assert (b[door[u]] - b[k] - Q.get(u, 0) + Q.get(v, 0)) % 3 == 0
        for v, payers in incoming.items():
            order = sorted(filter(working, contacts(v)), reverse=reverse)
            slots = sorted(3 + order.index(u) for u in payers)
            payments[v].extend(slots)
            held[v] += len(slots)
        assert {str(u): bytes(seq).hex() for u, seq in payments.items()} == cut
        lane ^= 1
    assert max(held.values()) == 1


def local(cuts):
    return bytes.fromhex("".join(row.get(str(Y), "") for row in cuts))


def directions(word):
    return "".join("I" if w < 3 else "R" for w in word)


def decode(word):
    d = directions(word[:36])
    return {"II": 1, "RR": -1, "RI": 0}[d[7] + d[35]]


def compare(order, cases):
    for n in range(18):
        words = [local(row["keep"][n]) for row in cases]
        if n != 16:
            assert words[1] == words[2]
            assert len(set(words)) == (1 if n < 6 else 2)

    trials = [row["keep"][16] for row in cases]
    words = list(map(local, trials))
    assert [decode(w) for w in words] == [1, -1, 0]
    assert all(len(w) == 38 and directions(w).count("R") == 11 for w in words)
    receipts = [[j for j, w in enumerate(word, 1) if w >= 3] for word in words]
    assert [(r[1], r[10]) for r in receipts] == [(11, 37), (8, 36), (8, 37)]
    assert directions(words[1])[:35] == directions(words[2])[:35]
    first = next(j for j in range(1, 39) if len({w[:j] for w in words}) == 3)
    assert first == (35, 36)[order]

    def dates(cuts):
        # Paid cut numbers audit the apparatus only. Never passed to decode.
        ticks = [
            j
            for j, row in enumerate(cuts, 1)
            for _ in bytes.fromhex(row.get(str(Y), ""))
        ]
        first_contact = [
            next((j for j, row in enumerate(cuts, 1) if str(u) in row), None)
            for u in sources
        ]
        for u, j in zip(sources, first_contact):
            if j is not None:
                assert bytes.fromhex(cuts[j - 1][str(u)])[0] >= 3
        return ticks[35], first_contact

    assert list(map(dates, trials)) == [
        (21, [None, 21, 21]),
        (20, [15, 33, 7]),
        (21, [15, 19, 21]),
    ]
    for row, word in zip(cases, words):
        # All post-purchase bilateral contacts, beyond just Y's reading.
        assert row["withdraw"][str(Y)] == row["keep"][15]
        assert row["replace"] == row["keep"][16]
        assert all(local(row["withdraw"][str(u)]) == word for u in sources[:2])
    neutral = str(sources[2])
    assert local(cases[2]["withdraw"][neutral]) == words[2]
    assert local(cases[1]["withdraw"][neutral]) == words[2]


def main():
    arrival["main"]()
    assert tuple(Q.get(u, 0) for u in (*sources, Y)) == (1, 2, 0, 0)
    catches = book(HERE.parent / "books.json.gz")["cases"]
    archive = book(HERE / "books.json.gz")
    assert len(archive) == 6
    for order in (0, 1):
        cases = []
        for source in sources:
            row = archive[f"{order}/{source}"]
            before = catches[f"{order}/catch/{source}"]["cuts"]
            assert row["catch"] == [cut["entries"] for cut in before]
            price = before[-1]["panel"]
            assert len(row["keep"]) == 18 and len(row["withdraw"]) == 4
            for n, cuts in enumerate(row["keep"]):
                replay(cuts, price, order, n)
            for u in (Y, *sources):
                replay(row["withdraw"][str(u)], price, order, 16, u)
            replay(row["replace"], price, order, 17, Y)
            cases.append(row)
        compare(order, cases)
    print("138 exposures checked. At 16, Y reads II, RR, RI at entries 8 and 36.")
    print("Vacate the neutral donor. The negative and zero books at Y now match.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

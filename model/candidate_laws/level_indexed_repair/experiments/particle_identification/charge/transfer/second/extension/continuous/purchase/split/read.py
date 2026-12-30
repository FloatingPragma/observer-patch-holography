"""Price every control, check the split funding and classify from Y's own directions."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
parent = run_path(str(HERE.parent / "read.py"))
arrival, book, local = (parent[k] for k in ("arrival", "book", "local"))
contacts, working, panel = (arrival[k] for k in ("contacts", "working", "panel"))
Q, B, sources, Y = (parent[k] for k in ("Q", "B", "sources", "Y"))
inner = arrival["ball"](Y, 3)
ring = arrival["ball"](Y, 4) - inner
GAP = 32674305


def replay(cuts, opening, first, second, reverse, tabs=(), roster=None, route=()):
    stock = Counter({u: n for u, (n, h) in opening.items()})
    hand = Counter({u: h for u, (n, h) in opening.items()})
    traffic, credits = Counter(zip(route, route[1:])), Counter(route[1:])

    def quote(i):
        if tabs:
            reading = panel(tabs[i], roster, traffic, credits)
            assert reading == {u: (stock[u], hand[u]) for u in opening}

    quote(0)
    stock[Y] += first
    lane = Y % 2
    for i, cut in enumerate(cuts):
        active = {u for u, n in stock.items() if n > 1}
        assert active
        if all(u % 2 != lane for u in active):
            lane ^= 1
        owed, entries = defaultdict(list), defaultdict(list)
        for u in active:
            if u % 2 != lane:
                continue
            for _ in range(min(stock[u] - 1, 3)):
                k = hand[u]
                v = contacts(u)[k]
                assert working(v) and v % 2 != lane
                entries[u].append(k)
                owed[v].append(u)
                stock[u] -= 1
                hand[u] = (k + 1) % 3
                b = B.get(u, (0, 0, 0))
                assert (b[hand[u]] - b[k] - Q.get(u, 0) + Q.get(v, 0)) % 3 == 0
                traffic[u, v] += 1
        for v, payers in owed.items():
            order = sorted(filter(working, contacts(v)), reverse=reverse)
            entries[v].extend(sorted(3 + order.index(u) for u in payers))
            stock[v] += len(payers)
            credits[v] += len(payers)
        assert cut == {str(u): bytes(row).hex() for u, row in entries.items()}
        if i == 0:
            assert len(entries[Y]) == min(first, 3)
            quote(1)
            stock[Y] += second
        lane ^= 1
    assert max(stock.values()) == 1
    quote(2)


def controls(row, reference, roster, order):
    catch = reference["cuts"]
    assert row["catch"] == [r["entries"] for r in catch]
    price = catch[-1]["panel"]
    assert row["tests"]["full"]["prices"][0] == price
    opening = {int(u): (2 - rows[0][0], rows[0][1]) for u, rows in price.items()}
    occupied = {u for u, (n, _) in opening.items() if n == 1}
    assert len(occupied) == 29 and len(opening) == 46
    route = [reference["grants"][0]]
    for cut in row["catch"]:
        (v,) = (int(u) for u, h in cut.items() if bytes.fromhex(h)[0] >= 3)
        route.append(v)
    assert route[-1] == Y
    withdrawn = {
        "full": set(),
        "gap": {GAP},
        "ring": occupied & ring,
        "3": occupied - inner,
        "2": occupied - arrival["ball"](Y, 2),
    }
    assert len(withdrawn["ring"]) == 5 and GAP in occupied
    assert len(withdrawn["2"]) == 24 and len(withdrawn["3"]) == 20
    assert GAP in arrival["ball"](Y, 2) - arrival["ball"](Y, 1)
    assert not (withdrawn["ring"] | {GAP}) & Q.keys()
    for key, costs in (
        ("full", {}),
        ("gap", {}),
        ("ring", {}),
        ("3", {1: 1, 2: 1}),
        ("2", {1: 3, 2: 3}),
    ):
        removed = withdrawn[key]
        assert Counter(Q[u] for u in removed if u in Q) == costs
        assert sum(Q.get(u, 0) for u in removed) % 3 == 0
        prepared = {u: (n - int(u in removed), h) for u, (n, h) in opening.items()}
        trial = row["tests"][key]
        assert len(trial["prices"]) == 3
        replay(
            trial["tickets"],
            prepared,
            1,
            13,
            order,
            trial["prices"],
            roster,
            route if not removed else (),
        )
    tests = row["tests"]
    assert tests["full"]["tickets"] == row["sweep"]["1+13"]
    clean = tests["ring"]["tickets"]
    assert clean == tests["3"]["tickets"]
    assert local(clean) == local(tests["full"]["tickets"])
    outer = Counter()
    for cut in clean:
        for u, raw in cut.items():
            if int(u) not in inner:
                assert int(u) in ring and all(c >= 3 for c in bytes.fromhex(raw))
                outer[int(u)] += len(bytes.fromhex(raw))
    assert len(outer) == 4 and max(outer.values()) == 1
    return opening


def decode(word):
    d = parent["directions"](word[:26])
    return {"II": 1, "RR": -1, "RI": 0}[d[8] + d[25]]


def compare(cases, order):
    for name in cases[0]["sweep"]:
        words = [local(row["sweep"][name]) for row in cases]
        if name != "1+13":
            assert words[1] == words[2]
    for key in ("gap", "2"):
        words = [local(row["tests"][key]["tickets"]) for row in cases]
        assert words[1] == words[2]
    full = [row["tests"]["full"]["tickets"] for row in cases]
    words = list(map(local, full))
    assert all(len(w) == 30 and sum(c >= 3 for c in w) == 8 for w in words)
    assert parent["directions"](words[1][:25]) == parent["directions"](words[2][:25])
    first_prefix = next(n for n in range(1, 31) if len({w[:n] for w in words}) == 3)
    assert first_prefix == (26, 25)[order]
    assert list(map(decode, words)) == [1, -1, 0]
    receipts = [[i for i, w in enumerate(word, 1) if w >= 3] for word in words]
    assert [(r[1], r[6]) for r in receipts] == [(12, 27), (9, 26), (9, 27)]
    for cuts, source, end, first in zip(full, sources, (14, 13, 14), (None, None, 22)):
        ticks = [
            i
            for i, cut in enumerate(cuts, 1)
            for _ in bytes.fromhex(cut.get(str(Y), ""))
        ]
        assert ticks[25] == end
        assert (
            next((i for i, cut in enumerate(cuts, 1) if str(source) in cut), None)
            == first
        )
    assert bytes.fromhex(full[1][7][str(sources[2])])[0] >= 3


def main():
    arrival["main"]()
    archive = book(HERE / "books.json.gz")
    simultaneous = book(HERE.parent / "books.json.gz")
    original = book(HERE.parents[1] / "books.json.gz")
    assert len(archive) == 6
    for order, roster in enumerate(original["rosters"]):
        cases = []
        for u in sources:
            key = f"{order}/{u}"
            row = archive[key]
            opening = controls(
                row, original["cases"][f"{order}/catch/{u}"], roster, order
            )
            assert len(row["sweep"]) == 105
            for total in range(1, 15):
                for a in range(1, total + 1):
                    cuts = row["sweep"][f"{a}+{total - a}"]
                    replay(cuts, opening, a, total - a, order)
                    if a >= 3 or a == total:
                        assert cuts == simultaneous[key]["keep"][total]
            cases.append(row)
        compare(cases, order)
    print(
        "630 schedules, 90 price panels. Only 1+13 resolves all launches through total 14."
    )
    print(
        "Y entries 9 and 26 survive the empty fourth ring. One neutral gap erases a distinction."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()

"""Check both sides of each transfer, each price and the three-credit forecast."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "reach.py"))
lab = design["lab"]
book, contacts, working = (lab[name] for name in ("book", "contacts", "working"))
transfers = runpy.run_path(str(HERE / "receive.py"))["transfers"]
Q, offsets = lab["Q"], lab["OFFSETS"]
NAMES = "WUVZXABCNYKLEPQDTFGHI"


def sparse(values):
    return {i: x % 3 for i, x in values.items() if x % 3}


def charged_cuts(batches, edges, roster, vacancies=()):
    """Continue through serial grants, keeping the cold reference and credit dates."""
    stock = Counter({u: int(u not in vacancies) for u in edges})
    start = {u: contacts(u).index(v) for u, v in edges.items()}
    hand = start.copy()
    credits, traffic, ledger = Counter(), Counter(), Counter()
    logs = defaultdict(bytearray)

    def check(prices):
        readings = lab["panel"](prices, roster, traffic, credits)
        assert readings.keys() == edges.keys()
        measured = {}
        for u, (count, k) in readings.items():
            assert (count, k) == (stock[u], hand[u])
            b = offsets.get(u, (0, 0, 0))
            measured[u] = (count - int(u not in vacancies)) * Q.get(u, 0) + b[k] - b[start[u]]
        # Beyond the instrument an arrival at an initially vacant station
        # can retain a sign. Do not silently drop it after the reunion.
        assert sparse(measured) == sparse({i: x for i, x in ledger.items() if i in edges})

    snapshots = []
    for batch in batches:
        check(batch["cold"])
        stock.update(batch["grants"])
        for i in batch["grants"]:
            ledger[i] += Q.get(i, 0)
        check(batch["admission"])
        for cut in batch["cuts"]:
            paid, received = Counter(), Counter()
            for name, raw in cut["entries"].items():
                u = int(name)
                for k in bytes.fromhex(raw):
                    assert k < 6
                    logs[u].append(k)
                    if k < 3:
                        assert stock[u] > 1 and k == hand[u]
                        hand[u] = (k + 1) % 3
                        v = contacts(u)[k]
                        paid[u, v] += 1
                        stock[u] -= 1
                        ledger[u] -= Q.get(v, 0)
                    else:
                        received[roster[name][1][k - 3], u] += 1
                        stock[u] += 1
                        ledger[u] += Q.get(u, 0)
                        credits[u] += 1
            assert paid and paid == received
            traffic.update(paid)
            check(cut["panel"])
            work = {u: n - 1 for u, n in stock.items() if n > 1}
            snapshots.append((work, sparse(ledger), traffic.copy(), credits.copy(), cut["panel"]))
        assert not any(n > 1 for n in stock.values())
    return snapshots, dict(logs)


def replay(row, edges, roster, priority, marks, mode=0, vacancy=None, chart=contacts):
    """Independent ordinary service, including exterior captures. No pages needed."""
    words = {int(i): bytes.fromhex(s) for i, s in row["books"].items()}
    occupied = {i: j for i, j in edges.items() if i != vacancy}
    empty = words.keys() - occupied.keys()
    doors = {i: chart(i) for i in occupied}
    events = transfers(doors, occupied, empty, priority, row["grants"], mode,
                       sum(map(len, words.values())))
    check = defaultdict(bytearray)
    ink = Counter(marks)
    for u, v, k, _ in events:
        check[u].append(8 * ink[u] + k)
        check[v].append(8 * ink[u] + 3 + roster[str(v)][1].index(u))
        ink[v] |= ink[u]
    assert check == words
    return words


def joined(first, second):
    a, b = first["books"], second["books"]
    return dict(grants=first["grants"] + second["grants"],
                books={u: a.get(u, "") + b.get(u, "") for u in a.keys() | b.keys()})


def readout(logs, u, roster):
    return [(roster[str(u)][1][k % 8 - 3], k // 8) for k in logs.get(u, ()) if k % 8 >= 3]


def past(books, roster, d, count=3):
    """Follow local predecessors and receipt-to-issue links, never the reverse."""
    earlier = defaultdict(set)
    roots = set()
    for u, words in books.items():
        doors, payers = roster[str(u)]
        counts = Counter()
        previous = None
        for word in words:
            edge = (u, doors[word]) if word < 3 else (payers[word - 3], u)
            counts[edge] += 1
            receipt = word >= 3
            event = edge, counts[edge], receipt
            if receipt:
                earlier[event].add((edge, counts[edge], False))
            if previous is not None:
                earlier[event].add(previous)
            if d == u and receipt and len(roots) < count:
                roots.add(event)
            previous = event
    assert len(roots) == count
    pending = list(roots)
    while pending:
        event = pending.pop()
        pending.extend(earlier[event] - roots)
        roots.update(earlier[event])
    return Counter(edge for edge, _, receipt in roots if receipt)


def reunion(raw, edges, roster, stations):
    d, p, q, t = stations
    w = next(iter(edges))
    assert raw["paired"]["grants"] == raw["gap"]["grants"] == [w, w]
    assert raw["first"]["grants"] == raw["second"]["grants"] == [w]
    sign = 2 * Q[w] % 3
    assert sign and {u: Q[u] for u in edges if u in Q} == {
        w: Q[w], list(edges)[4]: sign, p: Q[w], q: Q[w], t: Q[w]}
    cuts, direct = charged_cuts([raw["paired"]], edges, roster)
    gap, missing = charged_cuts([raw["gap"]], edges, roster, (t,))
    serial, separate = charged_cuts([raw["first"], raw["second"]], edges, roster)
    assert all(work != {d: 2} for work, *_ in gap + serial)
    index, = [j for j, (work, *_) in enumerate(cuts) if work == {d: 2}]
    work, delta, tickets, credits, panel = cuts[index]
    assert credits[d] == 3 and sum(tickets.values()) == 34
    assert past(direct, roster, d) == tickets
    assert [r[0] for r in panel[str(d)][:3]] == [0, 0, 1]
    assert delta == {d: sign, p: Q[w], q: Q[w], t: Q[w]}
    assert cuts[index + 1][0:2] == ({p: 1, q: 1}, {p: sign, q: sign, t: Q[w]})
    assert cuts[index + 1][2] - tickets == Counter({(d, p): 1, (d, q): 1})
    assert cuts[index + 2][1] == cuts[index + 1][1]
    assert not set(stations).intersection(cuts[index + 2][0])
    return tickets, dict(pair=direct, gap=missing, serial=separate)


def remove_marks(logs):
    return {i: bytes(k % 8 for k in row) for i, row in logs.items()}


def ball(start, radius):
    reached = {start}
    for _ in range(radius):
        reached |= {v for u in reached for v in contacts(u) if working(v)}
    return reached


def compare(edges, stations, priority, roster, raw, marked, controls):
    d, p, q, t = stations
    role = dict(zip(NAMES, edges, strict=True))
    names = {u: label for label, u in role.items()}
    w, v, z = (role[k] for k in "WVZ")
    ink = {v: 1, z: 2}
    expected = {d: q, p: role["K"], q: role["Y"], t: d}
    hits = Counter()
    local_ties, joint_ties = set(), set()
    ref = controls["pair"]
    prefix = ref[d][:4]
    assert len(ref[d]) == 6 and prefix[1] < 3 and all(prefix[k] >= 3 for k in (0, 2, 3))
    assert set(readout(ref, d, roster)) == {(u, 0) for u in (q, p, t)}
    near = ball(d, 3)
    assert w not in ball(d, 4) and w in ball(d, 5)
    farther = {role["U"], z}
    assert farther <= ball(d, 4)
    for pair, row, painted in zip(combinations_with_replacement(edges, 2),
                                  raw["cases"], marked["cases"], strict=True):
        assert row["grants"] == painted["grants"] == list(pair)
        launch = "".join(names[i] for i in pair)
        books = replay(row, edges, roster, priority, {})
        read = replay(painted, edges, roster, priority, ink)
        assert books == remove_marks(read)
        if launch == "WW":
            assert books == ref
        if books.get(d, b"")[:4] == prefix:
            local_ties.add(launch)
            if launch != "WW":
                assert all(books.get(i) != ref.get(i) for i in farther)
        if all(books.get(i) == ref.get(i) for i in stations):
            joint_ties.add(launch)
        if launch == "ZC":
            assert all(books.get(i) == ref.get(i) for i in near)
        for u, sender in expected.items():
            first = readout(read, u, roster)[:1]
            assert (first == [(sender, 3)]) == (launch == "WW")
            for bit in (1, 2):
                if first and first[0][0] == sender and first[0][1] & bit:
                    hits[u, bit] += 1
    assert local_ties == joint_ties == set("WW VK ZC XK XE CK NL".split())
    assert {a for a in joint_ties if sum(Q.get(role[i], 0) for i in a) % 3 == 0} == {
        "VK", "ZC", "CK", "NL"}
    payers = roster[str(p)][1]
    alternatives = 5 if payers.index(role["K"]) < payers.index(d) else 2
    assert [(hits[i, 1], hits[i, 2]) for i in stations] == [
        (21, 13), (2, alternatives), (27, 15), (21, 13)]

    # Challenge the first-receipt forecast outside the commissioned apparatus.
    assert marked["first"]["grants"] == marked["second"]["grants"] == [w]
    serial = joined(marked["first"], marked["second"])
    separate = replay(serial, edges, roster, priority, ink, "serial")
    assert remove_marks(separate) == controls["serial"]
    assert all(readout(separate, i, roster)[0][1] == 1 for i in stations)
    for mode, donor in (("from_v", v), ("from_z", z), ("gap", w)):
        changed = edges.copy()
        if donor != w:
            changed[donor] = w
        assert marked[mode]["grants"] == [w, donor]
        other = replay(marked[mode], changed, roster, priority, ink,
                       vacancy=t if mode == "gap" else None)
        assert readout(other, d, roster)[0] == (q, 3)
        assert other[d][2] % 8 >= 3 and other[d][3] % 8 < 3
        if mode == "gap":
            assert remove_marks(other) == controls["gap"]


def verify():
    raw = book(HERE / "range.json.gz")
    marked = book(HERE / "witness.json.gz")
    maximum = runpy.run_path(str(HERE / "maximum.py"))
    reference = None
    assert raw["rosters"] == marked["rosters"] and len(raw["rosters"]) == 2
    for priority, roster in enumerate(raw["rosters"]):
        for name, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(name))
            assert payers == sorted(filter(working, doors), reverse=bool(priority))
        for index, group in enumerate(design["layouts"]()):
            edges, stations = design["route"](group, contacts)
            key = f"{index}/{priority}"
            row = raw["data"].pop(key)
            tickets, controls = reunion(row, edges, roster, stations)
            compare(edges, stations, priority, roster, row, marked["data"].pop(key), controls)
            w, d = group[0], stations[0]
            labels = dict(zip(edges, NAMES, strict=True))
            normal = {(labels[i], labels[j]): n for (i, j), n in tickets.items()}
            if reference is None:
                reference = normal
            assert normal == reference
            test = maximum["Counts"](w, Q, Q[w], ready={}, units=2)
            assert all(i in test.sites and j in test.sites for i, j in tickets)
            close = ball(w, 2)
            assert maximum["survives"](test, d, [i for i, u in enumerate(test.sites) if u in close])
            assert test.accepts(d, tickets, set(stations))
            assert not test.accepts(d, tickets, {d})
            yield w, *stations, 2 * Q[w] % 3
    assert not raw["data"] and not marked["data"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for result in verify():
        print(*result)

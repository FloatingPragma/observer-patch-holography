"""What the junction, its outside readers and the price measurements establish."""

from collections import Counter, defaultdict
from hashlib import sha256
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
geom = run_path(str(HERE / "junctions.py"))
probe = run_path(str(HERE / "pair_probe.py"))
launch, payer = probe["launch"], probe["payer"]
near, q, check = geom["near"], launch["q"], launch["check"]
FUNDS = geom["FUNDS"]
LABELS = FUNDS[1:]
BOTH = tuple("/".join(pair) for pair in product(LABELS, repeat=2))
HASHES = {
    "junction": "835f540bbb49bedf336885a40d15ff1f8fc2c31ec6ac7743185be25356818db7",
    "junction_return": "06b07a521142ab4653c7087fe10626b36c13427dab813a213689690726a8d48a",
    "junction_price": "29fdbc755d20046aa46c272ceb2b6fb68bf53c076ee1f446228e64a0e7da29e6",
}


def archive(name):
    raw = gzip.decompress((HERE / f"{name}.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    data = json.loads(raw)
    assert len(data["rosters"]) == 2 and len(data["trials"]) == 12
    for rev, roster in enumerate(data["rosters"]):
        launch["check_roster"](roster, rev)
    return data


def outside(books, hidden):
    return tuple(sorted((u, words) for u, words in books.items() if int(u) not in hidden))


def order(p, x, y, books, roster):
    """The first two entries at P. Ties use both receiving priorities."""
    words = bytes.fromhex(books[str(p)])
    assert len(words) >= 2 and 3 <= words[0] < 6
    if words[1] >= 3:
        return 0
    return {x.t: -1, y.t: 1}[payer(books, roster, p)]


def read_one(arm, roster, forward):
    first, second = forward
    first_at_b = payer(first, roster, arm.b)
    if first_at_b is None:
        first_at_b = payer(second, roster, arm.b)
    if first_at_b == arm.w and payer(second, roster, arm.h) == arm.i:
        return "WW"
    if first_at_b == arm.o:
        if payer(second, roster, arm.h) == arm.i:
            return "WC"
        if payer(second, roster, arm.z) == arm.s:
            return "CC"
    return None


def read_two(relation, x, y, response, roster):
    """The laboratory certifies clearance, including complete empty books."""
    s, b = (y, x) if relation == 1 else (x, y)
    assert payer(response, roster, s.v) == s.c
    assert payer(response, roster, b.b) == b.o
    s_first = payer(response, roster, s.b) == s.w
    b_last = payer(response, roster, b.v) == b.c
    outcomes = []
    for left, right in product(range(3), repeat=2):
        if (left > right) - (left < right) != relation:
            continue
        st, bt = (right, left) if relation == 1 else (left, right)
        if (st == 0, bt == 2) == (s_first, b_last):
            outcomes.append(LABELS[left] + "/" + LABELS[right])
    result, = outcomes
    return result


def prepared(p, x, y, turned=None, empty=None):
    aims = {p: x.t, **x.preparation(p), **y.preparation(p)}
    if turned:
        aims.update(turned)
    stock = Counter(aims.keys() - {x.c, y.c, empty})
    last = {u: (near(u).index(v) - 1) % 3 for u, v in aims.items()}
    return stock, last


def segment(roster, start, *steps, later=None):
    """Check unmarked payment words independently. No scheduling data enter a reader."""
    stock, last = (part.copy() for part in start)
    # Full mixed-lane trials begin on zero. Retain the next lane at
    # clearance, since the two final silent visits preserve the phase.
    lane = 0
    for step in steps:
        logs = defaultdict(bytearray)
        stock.update(step["grants"])
        remaining = sum(len(raw) // 2 for raw in step["books"].values())
        while any(n > 1 for n in stock.values()):
            incoming = defaultdict(list)
            for u, n in list(stock.items()):
                if u % 2 != lane:
                    continue
                for _ in range(min(3, n - 1)):
                    last[u] = (last.get(u, -1) + 1) % 3
                    v = near(u)[last[u]]
                    logs[str(u)].append(last[u])
                    remaining -= 1
                    stock[u] -= 1
                    if not geom["drains"](202, v):
                        incoming[v].append(roster[str(v)][1].index(u))
            for v, slots in incoming.items():
                logs[str(v)].extend(3 + slot for slot in sorted(slots))
                remaining -= len(slots)
                stock[v] += len(slots)
            assert remaining >= 0
            if later and later[0] in incoming:
                u, prefix = later
                assert {k: v.hex() for k, v in logs.items()} == prefix
                stock[u] += 1
                later = None
            lane = 1 - lane
        assert later is None and remaining == 0
        assert {k: v.hex() for k, v in logs.items()} == step["books"]
    return +stock, last


def flight(row, start, panel, roster):
    """Bilateral directed counts, full inventories, free work and copied prices."""
    stock, last = (part.copy() for part in start)
    traffic, credits = Counter(), Counter()
    cold = check["panel"](row["cold"], roster, traffic, credits)
    assert cold == {u: (stock[u], (last[u] + 1) % 3) for u in panel}
    stock.update(row["grants"])
    signed = Counter()
    for u in row["grants"]:
        signed[u] += q.get(u, 0)
    total = sum(signed.values()) % 3
    logs, history = defaultdict(str), []

    def compare(prices):
        current = check["panel"](prices, roster, traffic, credits)
        assert current.keys() == cold.keys()
        for u, (n, ready) in current.items():
            n0, h0 = cold[u]
            assert n == stock[u] and ready == (last[u] + 1) % 3
            b = launch["shifts"].get(u, (0, 0, 0))
            value = (n - n0) * q.get(u, 0) + b[ready] - b[h0]
            assert (value - signed[u]) % 3 == 0
        assert sum(signed.values()) % 3 == total
        tasks = {u: n - 1 for u, n in stock.items() if n > 1}
        history.append((check["sparse"](signed), tasks))

    compare(row["admission"])
    lane = 0
    for cut in row["cuts"]:
        issued, received = Counter(), Counter()
        for key, words in cut["entries"].items():
            u = int(key)
            doors, slots = roster[key]
            logs[key] += words
            for op in bytes.fromhex(words):
                assert op < 6
                if op < 3:
                    assert op == (last[u] + 1) % 3
                    last[u] = op
                    issued[u, doors[op]] += 1
                else:
                    received[slots[op - 3], u] += 1
                    credits[u] += 1
        assert issued and issued == received
        tasks = history[-1][1]
        if not any(u % 2 == lane for u in tasks):
            lane = 1 - lane
        expected = {u: min(n, 3) for u, n in tasks.items() if u % 2 == lane}
        lane = 1 - lane
        assert Counter(u for u, v in issued.elements()) == expected
        for u, v in issued.elements():
            stock[u] -= 1
            stock[v] += 1
            signed[u] -= q.get(v, 0)
            signed[v] += q.get(v, 0)
        traffic.update(issued)
        compare(cut["panel"])
    assert not history[-1][1]
    end = segment(roster, start, dict(grants=row["grants"], books=logs))
    assert end == (+stock, last)
    return dict(logs), history, end


def trials(p, x, y, rows, roster):
    assert set(rows) == {"/".join(names) for names in product(FUNDS, repeat=2)}
    hidden = {x.w, x.c, y.w, y.c}
    sites = set(x + y + (p,)) - hidden
    ends = {}
    for key, row in rows.items():
        labels = key.split("/")
        active = [arm for arm, name in zip((x, y), labels, strict=True) if name]
        release = row["flight"]
        assert release["grants"] == x.grants(labels[0]) + y.grants(labels[1])
        first, history, end = flight(release, prepared(p, x, y), (x.t, p, y.t), roster)
        assert first == row["first"]
        if not active:
            assert not first
            continue
        ends[key] = end
        assert all(payer(first, roster, arm.l) == arm.k for arm in active)
        assert all(str(arm.l) not in first for arm in (x, y) if arm not in active)
        hub = bytes.fromhex(first[str(p)])
        assert near(p)[next(op for op in hub if op < 3)] == x.t
        assert all(q.get(arm.l, 0) == 0 for arm in active)
        if len(active) == 1 and "WW" in labels:
            arm, = active
            sign = {arm.t: q[arm.t]}
            assert (sign, {arm.t: 1}) in history and (sign, {p: 1}) in history
        if key == "WW/WW":
            assert len(hub) == 4 and [u < 3 for u in hub] == [False, False, True, True]
            both = {x.t: 1, y.t: 1}
            before = {u: q[u] for u in both}
            after = {u: 3 - q[u] for u in both}
            i = history.index((before, {p: 2}))
            assert history[i - 1] == (before, both) and history[i + 1] == (after, both)
        assert set(map(int, row["single"])) == sites
        for u, books in row["single"].items():
            segment(roster, end, dict(grants=[int(u)], books=books))
        s, b = [arm.s for arm in active], [arm.b for arm in active]
        results = []
        for cls, grants in (("forward", [s, b]), ("reverse", [b, s]), ("simultaneous", [s + b])):
            steps = row[cls]
            assert [step["grants"] for step in steps] == grants
            results.append(segment(roster, end, *steps))
        assert results[0] == results[1] == results[2]
        for arm in active:
            assert read_one(arm, roster, [step["books"] for step in row["forward"]]) == (
                labels[0 if arm == x else 1]
            )
    # Every occupied grant address is covered. Funding any other vacancy is silent.
    assert all(set(stock) <= sites | hidden for stock, last in ends.values())
    for arm, keys in ((x, [n + "/" for n in LABELS]), (y, ["/" + n for n in LABELS])):
        assert len({outside(rows[k]["first"], hidden) for k in keys}) == 1
        for u in sites:
            a, b, c = [outside(rows[k]["single"][str(u)], hidden) for k in keys]
            assert (a != b, b != c) == (u in (arm.f, arm.s), u in (arm.a, arm.b))
        for mode, size in (("forward", 3), ("reverse", 2), ("simultaneous", 2)):
            assert len({tuple(outside(r["books"], hidden) for r in rows[k][mode])
                        for k in keys}) == size
    groups = defaultdict(list)
    for key in BOTH:
        groups[outside(rows[key]["first"], hidden)].append(key)
    assert sorted(map(len, groups.values())) == [1, 2, 3, 3]
    assert any(set(group) == {"WW/WW", "WC/WC", "CC/CC"} for group in groups.values())
    # Even conditioning the choice of grant on the entire outside history fails here.
    group = {"WW/WC", "WW/CC", "WC/CC"}
    assert any(set(g) == group for g in groups.values())
    assert max(len({outside(rows[k]["single"][str(u)], hidden) for k in group})
               for u in sites) == 2
    return ends


def two(p, x, y, early, extra, ends, roster):
    assert set(extra["queries"]) == set(BOTH)
    for key, row in extra["queries"].items():
        assert row["first"] == early[key]["first"]
        relation = order(p, x, y, row["first"], roster)
        left, right = (LABELS.index(name) for name in key.split("/"))
        assert relation == (left > right) - (left < right)
        for mode, sites in (("SB", [x.s, y.b]), ("BS", [x.b, y.s])):
            segment(roster, ends[key], dict(grants=sites, books=row[mode]))
        chosen = "BS" if relation == 1 else "SB"
        assert read_two(relation, x, y, row[chosen], roster) == key


def recalibrate(p, x, y, arm, ref, early, extra, price, ends, order2, order3):
    w, a, b, c = arm[:4]
    baseline = early["WC/WC"]["first"]
    pair = (x.t, p, y.t)
    for label in LABELS:
        case = extra["turns"][f"{w}/{label}"]
        assert case["grants"] == arm.grants(label) + ref.grants("WC")
        books, _, end = flight(case, prepared(p, x, y, {w: c}), pair, order2)
        assert payer(books, order2, ref.l) == ref.k
        if label == "WW":
            assert outside(books, {w, c}) == outside(baseline, {w, c})
            assert end == ends["WC/WC"]
        if label == "WC":
            assert order(p, x, y, books, order2) == (1 if arm == x else -1)
        if label == "CC":
            assert str(arm.l) not in books and payer(books, order2, arm.v) == c
        else:
            assert payer(books, order2, arm.l) == arm.k

    # Credit-triggered WW, with the original directions.
    stagger = price[f"{w}/credit"]
    early_w = bytes.fromhex(stagger["prefix"][str(w)])
    assert len(early_w) == 2 and near(w)[early_w[0]] == a
    assert payer(stagger["prefix"], order3, w) == a
    assert all(stagger["first"][u].startswith(words) for u, words in stagger["prefix"].items())
    assert outside(stagger["first"], {w, c}) == outside(baseline, {w, c})
    segment(order3, prepared(p, x, y), dict(grants=[w] + ref.grants("WC"),
                                           books=stagger["first"]), later=(w, stagger["prefix"]))

    # Three distinct amounts added, one common paid continuation.
    replies = []
    increments = set()
    reference_tail = early["WC/WC"]["flight"]["cuts"][1:]
    for door, grants in ((a, [w, b, c]), (c, [w, w, b]), (b, [w, w, w])):
        case = price[f"{w}/{door}"]
        start = prepared(p, x, y, {w: door}, b)
        assert case["flight"]["grants"] == grants + ref.grants("WC")
        books, history, end = flight(case["flight"], start, (w, *pair), order3)
        assert case["first"] == books
        assert [cut["entries"] for cut in case["flight"]["cuts"][1:]] == [
            cut["entries"] for cut in reference_tail
        ]
        assert outside(books, {w, b, c}) == outside(baseline, {w, b, c})
        assert end == ends["WC/WC"]
        increments.add(sum(history[0][0].values()) % 3)
        assert [step["grants"] for step in case["reply"]] == [[arm.s], [arm.b]]
        segment(order3, end, *case["reply"])
        replies.append(case["reply"])
    assert increments == {0, 1, 2} and replies[0] == replies[1] == replies[2]


def region():
    """Compare single grants across every edge and restore the sign on triples."""
    raw = gzip.decompress((HERE / "junction_region.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "91b5447118b6e831e2334611b08a09702fc473a7c1d166e0488b070f5e98912d"
    data = json.loads(raw)
    offsets = launch["shifts"]
    sites = set(offsets)
    connected = {min(sites)}
    for _ in sites:
        connected.update(v for u in tuple(connected) for v in near(u) if v in sites)
    assert connected == sites
    assert len(data["edges"]) == 210 and len(data["triples"]) == 66
    assert len(data["rosters"]) == 2

    def meter(books):
        return sum(table[next(op for op in bytes.fromhex(books[str(u)]) if op < 3)]
                   for u, table in offsets.items()) % 3

    def match(rows, w, variants, hidden, full):
        assert len({outside(r["issue"]["books"], hidden) for r in rows}) == 1
        assert all(r["close"] == rows[0]["close"] for r in rows)
        final, readings = [], set()
        for row, (k, grants) in zip(rows, variants, strict=True):
            last = {u: (u // 8 + u - 1) % 3 for u in sites}
            last[w] = (k - 1) % 3
            start = Counter(sites), last
            closing = dict(grants=sorted(sites), books=row["close"])
            assert row["issue"]["grants"] == grants
            final.append(segment(roster, start, row["issue"]))
            segment(roster, start, row["issue"], closing)
            if full:
                segment(roster, start, dict(grants=sorted(sites), books=row["opening"]))
                prediction = (meter(row["close"]) - meter(row["opening"])) % 3
                readings.add(prediction)
                assert prediction == sum(q.get(u, 0) for u in grants) % 3
        assert all(end == final[0] for end in final)
        if full:
            assert readings == {0, 1, 2}

    for rev, roster in enumerate(data["rosters"]):
        launch["check_roster"](roster, rev)
        for w in q:
            for k, u in enumerate(near(w)):
                if u in sites:
                    rows = data["edges"][f"{rev}/{w}/{k}"]
                    match(rows, w, [(k, [w]), ((k + 1) % 3, [u])], {w, u}, False)
            if set(near(w)) <= sites:
                _, b, c = near(w)
                variants = [(0, [w, b, c]), (2, [w, w, b]), (1, [w, w, w])]
                match(data["triples"][f"{rev}/{w}"], w, variants, {w, b, c}, True)
    return len(sites)


def audit():
    assert region() == 85
    data, controls, prices = map(archive, HASHES)
    sites, signs = set(), Counter()
    for p, x, y in geom["places"](q):
        signs[q[x.t]] += 1
        for rev, roster in enumerate(data["rosters"]):
            key = f"{p}/{rev}"
            sites.add(key)
            rows = data["trials"][key]
            ends = trials(p, x, y, rows, roster)
            extra, price = controls["trials"][key], prices["trials"][key]
            order2, order3 = controls["rosters"][rev], prices["rosters"][rev]
            two(p, x, y, rows, extra, ends, order2)
            for arm, ref in ((x, y), (y, x)):
                recalibrate(p, x, y, arm, ref, rows, extra, price, ends, order2, order3)
    assert len(sites) == 12 and signs == {1: 3, 2: 3}
    return len(sites)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(audit(), "junction and priority settings")

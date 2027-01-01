"""What the relay can predict with one intake, two intakes or the source trigger."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).with_name("check.py")))
V = run_path(str(Path(__file__).with_name("recurrence.py")))
Z, W, D, EX = (R[k] for k in ("Z", "W", "D", "EX"))


def changes(rel, bits, start=120):
    sample = rel[start:start + 4]
    assert rel[start:156] == sample * ((156-start)//4)
    assert sum(x for x, y, d in sample) == sum(y for x, y, d in sample) == 1
    cycle = tuple(int(0 in d) for _, _, d in sample)
    assert len(cycle) == 4 and sum(cycle) == 2
    assert tuple(bits[start:156]) == cycle * ((156-start)//4)
    assert sum(bits[start + 4:140]) > 0
    costs = [(len(d), d[0]) for _, _, d in sample]
    for (x, y, d), (n, h) in zip(sample, costs, strict=True):
        assert n == 1 + x + y and d == tuple((h+i) % 3 for i in range(n))
    jobs, gain, loss = count(costs)
    assert R["response"](bits) == 4 * (jobs + gain - loss)
    return gain, loss


def count(costs):
    jobs = sum(n >= 2 for n, h in costs)
    gain = int((3, 2) in costs)
    loss = sum(
        cost == (2, 0) and costs[(i+1) % 4][0] == 2
        for i, cost in enumerate(costs)
    )
    return jobs, gain, loss


def finite_proof():
    cases = 0
    for lengths in product((1, 2, 3), repeat=4):
        if sum(lengths) != 6:
            continue
        for first in range(3):
            h = first
            costs, paid = [], []
            for n in lengths:
                costs.append((n, h))
                paid.append(int((-h) % 3 < n))
                h = (h + n) % 3
            assert h == first and sum(paid) == 2
            jobs, gain, loss = count(costs)
            assert jobs + gain - loss == sum(v * (1-paid[i-1]) for i, v in enumerate(paid))
            cases += 1
    assert cases == 30


def pooled():
    counts = defaultdict(Counter)

    def add(name, raw, pr, pair):
        rel, bits = W["arrivals"](raw, pr, pair)
        counts[name][changes(rel, bits)] += 1

    for pr, pair, h, k, init, bills, tests in D["records"]():
        for raw, _ in tests:
            add("ordinary", raw, pr, pair)
    buf = decompress((EX / "pulse.json.gz").read_bytes())
    assert sha256(buf).hexdigest() == run_path(str(EX / "second.py"))["SHA"]
    for pr, pair, h, first, u, r, m, at, raw, _ in json.loads(buf):
        add("pulse", raw, pr, pair)
    buf = decompress((EX / "split.json.gz").read_bytes())
    assert sha256(buf).hexdigest() == W["S"]["SHA"]
    for pr, pair, h, first, u, amount, pos, raw, _ in json.loads(buf):
        add("split", raw, pr, pair)
    for name in ("books", "sales"):
        for pr, pair, h, first, u, amount, m, pos, raw, *_ in Z["load"](name):
            add(name, raw, pr, pair)
    print(dict(counts))
    assert counts == {
        "ordinary": {(0, 0): 2264, (1, 0): 104, (0, 1): 872},
        "pulse": {(0, 0): 280, (0, 1): 80},
        "split": {(0, 0): 40, (0, 1): 40},
        "books": {(0, 0): 520}, "sales": {(0, 0): 160}
    }


def obstruction():
    panels = D["records"]()
    # Join the complete menu of prices to the same slot, not just its margins.
    bills = {}
    for file in ("customers", "long"):
        for pr, pair, hand, first, prep, m, _, raw, _, samples in R["load"](file):
            if m:
                continue
            j, test = R["passive"]()[pr, tuple(pair), tuple(hand), first, prep, m]
            assert raw == test[0]
            for at, (_, menu) in enumerate(samples, 121):
                bills.setdefault((j, at), []).append(tuple(
                    tuple(sale[0]) for buyers in menu for sale in buyers
                ))
    assert len(bills) == 32 and all(len(v) == 2 for v in bills.values())
    for group, lo in zip(R["QUARTETS"], (0, 4), strict=True):
        blocks, values, reports = [], [], []
        for j in group:
            pr, pair, h, prep, init, opening_bills, tests = panels[j]
            assert not pr and pair == [21, 38] and h[4] == 0 and h[7] == 1
            assert prep == (3 if lo else 0)
            raw, report = tests[0]
            reports.append(tuple(report[0]))
            rel, bits = W["arrivals"](raw, pr, pair)
            a = b = 0
            states = []
            for (x, y, doors), bit in zip(rel, bits, strict=True):
                charges = tuple(bills.get((j, len(states)+1), ()))
                states.append((a, x, y, doors, b, bit, charges))
                a += len(doors)
                b += bit
            assert len(states) == 160
            blocks.append(states)
            values.append(R["response"](bits))
        fail = [
            i+1 for i, (a, b, c, d) in enumerate(zip(*blocks, strict=True))
            if Counter((a, b)) != Counter((c, d))
        ]
        assert fail == ([3, 4] if lo else [])
        assert values == [4, 4, 8, 8]
        assert Counter(reports[:2]) != Counter(reports[2:])
        if not lo:
            words = ["".join(str(row[5]) for row in blk[140:144]) for blk in blocks]
            assert words == ["1100", "0011", "1010", "0101"]
            assert Counter(r[:2] for r in reports[:2]) == Counter(r[:2] for r in reports[2:])
            assert [r[2] for r in reports] == [1, 1, 2, 0]
        print("Panel", group, "unmatched slots", fail, "starts", values)


def prediction(first_door, second, m):
    # Decode the triggering side bits. Issue words follow by the cyclic hand.
    switch = 4*((m+1)//3) + 4 - first_door + int(second and m % 3 == 1)
    a = ["11", "00", "00", "00"]
    b = ["10", "00", "01", "00"]
    sides = (["00"] * (6 - first_door) + a * 40)[:switch-1]
    if not second:
        sides += ["10", "10", "01"] + b * 40
    elif m % 3 == 0:
        sides += ["10", "10", "01", "10"] + a[3:] + a * 40
    elif m % 3 == 1:
        sides += ["10", "10", "11"] + a[3:] + a * 40
    else:
        sides += ["10", "10", "11"] + a[2:] + a * 40
    h = first_door
    rows = []
    for xy in sides[:159]:
        x, y = map(int, xy)
        d = tuple((h+k) % 3 for k in range(1+x+y))
        rows.append((x, y, d))
        h = (d[-1]+1) % 3
    assert switch == next(i+1 for i in range(40,159) if rows[i] != rows[i-4])
    return rows, switch


def forecast_gaps():
    totals, mistakes = Counter(), 0
    for pr, pair, hand, first, u, amount, m, pos, raw, *_ in Z["load"]("sales"):
        rows, bits = W["arrivals"](raw, pr, pair)
        for i in range(1, 157):
            x, y, z = rows[i]
            if 1 not in z:
                continue
            # Direct issues to the sponsor enclosing this particular side issue.
            j = z.index(1)
            previous = max(k for k in range(i+1) if bits[k] and (k < i or 0 in z[:j]))
            following = next(
                k for k in range(i, 159) if bits[k] and (k > i or 0 in z[j+1:])
            )
            gap = following - previous
            c = x + y
            pred = 3-c-int(c == 1 and x and rows[i-1][0])+int(c == 2 and j == 2)
            assert pred == gap
            totals[m, gap] += 1
            mistakes += int(gap != 3-c)
    groups = [tuple(totals[m, i] for i in (1, 2, 3)) for m in (70, 72, 74, 76)]
    assert groups == [(1260, 664, 1220), (1280, 624, 1240),
                      (1320, 544, 1280), (1300, 584, 1260)]
    assert sum(totals.values()) == 12576 and mistakes == 200


def reaches(raw, pr, pair, pos):
    ids, p = R["IDS"], R["P"]
    _, _, relay, _, _, sponsor = D["outside"](pair)
    # A position is the length of the reached prefix. Match by directed ordinal.
    for u, v in ((pair[1], relay), (relay, sponsor)):
        book = bytes.fromhex(raw[ids.index(u)])
        door = p["NEAR"][ids.index(u)].index(v)
        launch = book.index(door, pos)
        ordinal = book.count(door, 0, launch)
        other = bytes.fromhex(raw[ids.index(v)])
        arrival = 3 + p["slots"](pr)[v].index(u)
        pos = [i+1 for i, op in enumerate(other) if op == arrival][ordinal]
    turns, rem = divmod(sum(x < 3 for x in other[:pos]), 3)
    assert not rem and turns < 140
    return turns


def source():
    domain = {
        (*key, prep, m)
        for key in D["singles"]() for prep in (1, 2) for m in range(48, 95)
    }
    # Cross-check the common histories on all other receipts for the same run.
    existing = {}
    for name in ("books", "sales"):
        for pr, pair, h, first, u, a, m, pos, raw, f, *_ in Z["load"](name):
            if a == 5:
                existing[pr, tuple(pair), tuple(h), first, pair.index(u)+1, m] = (pos, raw, f)
    for pr, pair, h, first, prep, m, pos, raw, f, _ in R["load"]("long"):
        if m:
            key = pr, tuple(pair), tuple(h), first, prep, m
            assert key not in existing or existing[key] == (pos, raw, f)
            existing[key] = pos, raw, f
    assert len(existing) == 680
    passive = {
        (pr, tuple(pair), tuple(h), first, prep): W["arrivals"](test[0], pr, pair)
        for pr, pair, h, prep, _, _, tests in D["records"]() if prep in (1, 2)
        for first, test in zip((40, 19), tests, strict=True)
    }
    switched, events = [], Counter()
    prices = defaultdict(dict)
    main = R["load"]("source")
    problems = Counter()
    pairs = Counter()
    due = []
    boundary = R["load"]("boundary")
    extra = {
        (*key, prep, m) for key in V["openings"]() for prep in (1, 2)
        for m in (3, 4, 5, 6, 7, 95, 96, 97, 98, 99, 100, 101)
    }
    corrections = Counter()
    for pr, pair, h, first, prep, m, at, raw, f, bought in main + boundary:
        pair = tuple(pair)
        key = pr, pair, tuple(h), first, prep, m
        edge = m < 48 or m > 94
        (extra if edge else domain).remove(key)
        new = key not in existing
        if not new:
            assert existing.pop(key) == (at, raw, f)
        expected, grants = Z["S"]["trial"](key[:4], pair[prep-1], (5, 0), threshold=m)
        assert tuple(map(bytes.fromhex, raw)) == expected
        assert f == Z["C"]["reports"](pr, expected)
        assert [(pair[1], 5, at)] == [
            grant for batch in grants.values() for grant in batch if grant[0] == pair[1]
        ]
        ids, p = R["IDS"], R["P"]
        customer = pair[1]
        index = ids.index(customer)
        book = expected[index]
        assert book[at-1] >= 3 and book[at] < 3
        credit = sum(d >= 3 for d in book[:at])
        last = max(i for i in range(at) if book[i] < 3)
        batch = at - last - 1
        assert credit - batch < m <= credit
        assert len(bought) == 1
        bill, pages = bought[0]
        job = tuple((h[index]+at-credit+k) % 3 for k in range(3))
        assert pages == R["signed_job"](p["slots"](pr), 0, customer, (), job)
        saved = 3-sum(bill)
        assert (m < 4 or saved == batch) and bill == [0]*saved+[1]*(3-saved)
        assert saved == 1 + int(prep == 1 and m >= 5 and m%3 != 1)
        assert credit-m == int(prep == 1 and m%3 == 2)
        history = prices[key[:-1]]
        if at in history:
            assert history[at] == (saved, book[:at], bought, raw, f)
        history[at] = (saved, book[:at], bought, raw, f)
        rel, bits = W["arrivals"](raw, pr, pair)
        predicted = 4 * (3 - prep)
        if m >= 5:
            gate = rel[0][2][0]
            current, steady, _ = V["sample"](prep, gate, m, 141 + (m == 101))
            far = D["outside"](pair)[-1]
            assert (customer, 5, at) in grants[2*current + int(first != far)]
            word = V["BIT"][prep][(m-5) % 3]
            assert bits[steady-1:159] == list(map(int, (word * 40)[:160-steady]))
            assert bits[steady-2] != int(word[-1])
        if m not in (3, 48):
            # 'last' indexes the last issue in the preceding batch. The
            # preceding sale must end immediately before that batch.
            before = max(i for i in history if i < at)
            a, prefix = history[before][:2]
            assert prefix == book[:before] and all(x < 3 for x in book[before:last+1])
            assert before <= last and book[before-1] >= 3
            if m == 4:
                assert a == saved == 1
            else:
                assert predicted == 4 * max(a, saved)
                if not edge:
                    pairs[a, saved, predicted] += 1
        if edge:
            first_window = V["mark"](bits[139:156])
            if m == 101:
                early_start = int(steady == 141)
                assert first_window == (8, predicted - early_start)
                corrections[prep, early_start] += 1
                assert V["mark"](bits[140:157]) == (8, predicted)
            else:
                assert first_window == (8, predicted)
            continue
        starts = R["response"](bits)
        assert starts == predicted
        assert (starts != 4*saved) == (prep == 1 and m%3 == 1)
        problems[new, starts != 4*saved] += 1
        due.append(reaches(raw, pr, pair, at))
        early, s = prediction(rel[0][2][0], prep == 2, m)
        absent, silent = passive[key[:-1]]
        assert absent[:s-1] == rel[:s-1] and silent[:s] == bits[:s]
        h0 = int(prep == 2 and m % 3 == 1)
        assert absent[s-1:s+1] == [(0, 0, (h0,)), (0, 0, (h0+1,))]
        assert rel[s-1:s+1] == [
            (1, 0, (h0, h0+1)), (1, 0, ((h0+2) % 3, h0))
        ]
        assert (silent[s], bits[s]) == (0, 1)
        events[h0] += 1
        switched.append(s)
        assert 0 <= s+1-due[-1] <= 2
        assert early == rel[:159] and bits[:159] == [int(0 in z) for _, _, z in early]
        assert changes(rel, bits, 132) == (0, 0)
    print("Source", problems, pairs, "first contacts at sponsor", min(due), max(due))
    assert events == {0: 1560, 1: 320} and (min(switched), max(switched)) == (66, 129)
    assert (min(due), max(due)) == (65, 130)
    assert not domain and not existing
    assert len(main) == 1880 and len(boundary) == 480 and not extra
    assert corrections == {(1, 0): 12, (2, 0): 12, (1, 1): 8, (2, 1): 8}
    print("Boundary", corrections)
    assert sum(map(len, prices.values())) == 1580 + 480 - 60
    assert sum(pairs.values()) == 1840
    assert pairs == {(1, 1, 4): 920, (1, 2, 8): 600, (2, 1, 8): 320}
    assert sum(n for (_, missed), n in problems.items() if missed) == 320
    assert sum(n for (new, _), n in problems.items() if new) == 1200


def controls():
    counts = Counter()
    prefixes = {}
    for pr, pair, h, first, u, a, m, at, raw, _, *_ in Z["load"]("books"):
        if m != 48:
            continue
        key = pr, tuple(pair), tuple(h), first, u
        b = bytes.fromhex(raw[R["IDS"].index(pair[1])])[:at]
        assert prefixes.setdefault(key, b) == b
        _, bits = W["arrivals"](raw, pr, pair)
        arm = pair.index(u)
        starts = R["response"](bits)
        assert starts == {0: (4,4), 1: (8,8), 4: (8,8), 5: (8,4), 6: (4,8)}[a][arm]
        counts[a, arm] += 1
    assert len(counts) == 10 and set(counts.values()) == {20}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert V["IDS"] == R["IDS"] and V["NEAR"] == R["P"]["NEAR"]
    assert V["openings"]() == set(D["singles"]())
    V["check"]()
    finite_proof()
    pooled()
    obstruction()
    forecast_gaps()
    controls()
    source()

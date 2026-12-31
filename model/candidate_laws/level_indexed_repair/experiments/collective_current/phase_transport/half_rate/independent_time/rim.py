"""Audit exterior weighing, responses and blind seven-site forecasts."""
from collections import Counter, defaultdict
from functools import cache
import gzip
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INV = run_path(str(HERE / "rim_inverse.py"))
SIX = run_path(str(HERE / "transfer.py"))
BILL = SIX["OLD"]["bill"]
LAYOUT = cache(SIX["DESIGN"]["layout"])
DIGESTS = {
    "rim": "e738568fb6613a79d46c6332e9c68e78c839c98996ae7adb5c2d616ad06015d5",
    "strobe": "2ba4dbd9d90d26ca9bfe9cd4bdee52d9e66645c523e22453f40b0a89722f8612",
    "aliases": "c724ee63b0a961803a3e500f58366d5acd39cc995ec9a81db31fc0ef05383c1b",
}


def load(name):
    raw = gzip.decompress((HERE / (name+".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGESTS[name]
    return json.loads(raw)


def passive(chart, ring, records, n):
    books = {int(u): bytes.fromhex(w) for u, w in records.items() if int(u) not in ring}
    assert set(books) == chart.keys()-set(ring)
    rows = INV["crossings"](chart, ring, books, n)
    return INV["canonical"](chart, ring, rows)


def bit(book, slot, ordinal):
    """No scheduler, other books, controller cut, preparation or dose."""
    intakes = 0
    for incoming, block in groupby(book, key=lambda x: x % 8 >= 3):
        if incoming:
            payers = [x % 8-3 for x in block]
            assert payers == sorted(set(payers))
            intakes += 1
        elif intakes == ordinal:
            return int(slot in payers)
    raise AssertionError("Missing or unclosed reply")


def apparatus(chart, ring, reader, route):
    a, _, p, s = reader
    relay = a
    if route:
        p, = set(chart[ring[6]][0])-set(ring)
        s, = set(chart[ring[5]][0])-set(ring)
        a, relay = ring[6], ring[5]
    out = chart[p][0]
    target = out.index(a)
    bypass = out[target-1]
    assert p not in ring and s not in ring and bypass not in ring
    assert set(chart[bypass][0]).isdisjoint(ring)
    assert set(chart[bypass][0]).isdisjoint(chart[s][0])
    assert set(chart[s][0]).intersection(ring) == {relay}
    return p, s, a, relay, bypass, (target+1) % 3


def shot(chart, ring, reader, k, route, dose, record, pulses=()):
    tickets, books, *adjustments = record
    p, s, a, relay, bypass, trigger = apparatus(chart, ring, reader, route)
    # Only the receiver sees the signal. Audit the controlled actions separately.
    receiver = bytes.fromhex(books[str(s)][1])
    reply = bit(receiver, chart[s][1].index(relay), 2*k+1+route)
    pos, raw = books[str(p)]
    payer = bytes.fromhex(raw)
    prefix = [q % 8 for q in payer[:pos]]
    assert prefix[-1] == trigger and prefix.count(trigger) == k+route
    assert len(tickets) == dose and dose in (1, 2)
    for j, (u, v, issue, receipt, debit, _) in enumerate(tickets):
        assert (u, v) == (p, (bypass, a)[j])
        assert chart[u][0][issue % 8] == v
        assert payer[pos+j] == issue
        assert debit == sum(q < 3 for q in prefix)+j+1
        assert receipt % 8 == 3+chart[v][1].index(u) and receipt//8 == issue//8
        n, page = books[str(v)]
        assert bytes.fromhex(page)[n] == receipt
    if pulses:
        extra, = adjustments
        assert [x[0] for x in extra] == [n for n, _ in pulses]
        for (ordinal, when, job), (_, action) in zip(extra, pulses, strict=True):
            commands = [w % 8 for w in receiver[:when]]
            assert commands[-1] == 1 and commands.count(1) == ordinal
            assert bool(job) == bool(action)
            if action:
                u, v, issue, receipt, debit, credit = job
                assert (u, v) == (s, relay) and receiver[when] == issue
                assert issue % 8 == 2 and chart[s][0][2] == relay
                assert debit == 1+sum(q < 3 for q in commands)
                incoming = [q for q in bytes.fromhex(books[str(relay)][1]) if q % 8 >= 3]
                assert incoming[credit-1] == receipt and receipt//8 == issue//8
                assert receipt % 8 == chart[relay][1].index(s)+3
    else:
        assert not adjustments
    return reply


def weighing(chart, ring, prices, mode):
    for dose, (offers, records) in enumerate(prices):
        ports, stream = passive(chart, ring, records, 12)
        counts, _ = INV["infer"](ports, stream)
        if not dose:
            assert stream[:4]*3 == stream
        if dose:
            assert next(j+1 for j, group in enumerate(counts) if len(group) == 1) == {
                "-": 9, "f": 12, "o": 8, "b": 8}[mode]
        else:
            assert counts[7:10] == [{5: 2, 6: 96, 7: 1}, {5: 2, 6: 96}, {6: 96}]
            ordinary = stream
        predicted, = counts[-1]
        assert set(map(int, offers)) == set(ring)
        measured = {}
        for u in set(ring):
            original, bonus = offers[str(u)]
            bill = BILL(u, chart, original)
            assert BILL(u, chart, bonus) == bill-1 and original[1] == bonus[1]
            measured[u] = 12-bill
        assert sum(measured.values()) == predicted == 6+dose
        if not dose:
            prices0 = measured
        else:
            assert measured == prices0 | {ring[0]: prices0[ring[0]]+1}
            # Price the region after each crossing from both exteriors.
            excess = [1]
            for (arrivals, targets), (base, contacts) in zip(stream, ordinary, strict=True):
                excess.append(excess[-1]+sum(arrivals)-sum(base)-len(targets)+len(contacts))
            assert excess.index(0) == (1 if mode in "fb" else 3)
            assert 1 in excess[excess.index(0)+1:]


def check_rim():
    data = load("rim")
    misses = Counter()
    for level, rev, i, arm in product((5, 202), (0, 1), range(3), "-fob"):
        _, readers, rings, chart, _ = LAYOUT(level)
        ring, reader = rings[i], readers[i]
        prices, shots = data.pop(f"{level}/{rev}/{i}/{arm}")
        assert len(prices) == 2
        weighing(chart, ring, prices, arm)
        for k, route in product(range(3, 5 if level == 5 else 9), (0, 1)):
            control, active = shots.pop(f"{k}/{route}")
            args = chart, ring, reader, k, route
            _, s, _, relay, _, _ = apparatus(chart, ring, reader, route)
            slot = chart[s][1].index(relay)
            assert bit(bytes.fromhex(prices[0][1][str(s)]), slot, 2*k+1+route) == 0
            assert shot(*args, 1, control) == 0
            response = shot(*args, 2, active)
            if route:
                word = bytes.fromhex(active[1][str(s)][1])
                groups = [tuple(chart[s][0][q % 8] for q in g) for incoming, g in
                          groupby(word, key=lambda a: a % 8 >= 3) if not incoming]
                absent = relay not in groups[2*k+1]
                assert absent == (i == 0 and (level == 5 or k == 8))
            expected = int(arm in ("ob" if (k+route) % 2 else "fb"))
            if response != expected:
                assert not response
                misses[level, i, route, k, arm] += 1
        assert not shots
    assert not data
    assert misses == {(level, 0, 1, k, arm): 2 for level, k, alternatives in
                      ((5, 3, "fb"), (5, 4, "ob"), (202, 8, "ob")) for arm in alternatives}


def check_strobe():
    data = load("strobe")
    for level, k, actions in (
        (202, 8, {"90": "0000", "91": "0011"}),
        (5, 3, {"40": "0000", "41": "0101"}),
        (5, 4, {"40": "0000", "41": "0011", "50": "0000", "51": "0000",
                "4050": "0000", "4051": "1111", "4150": "0011", "4151": "1111"}),
    ):
        _, readers, rings, chart, _ = LAYOUT(level)
        for code, rev in product(actions, (0, 1)):
            pulses = list(zip(map(int, code[::2]), map(int, code[1::2]), strict=True))
            for arm, want in zip("-fob", actions[code], strict=True):
                sham, exposed = data.pop(f"{level}/{rev}/{arm}/{k}/{code}")
                args = chart, rings[0], readers[0], k, 1
                assert shot(*args, 1, sham, pulses) == 0
                assert shot(*args, 2, exposed, pulses) == int(want)
    assert not data


def witness(chart, ring, records, amounts, doors):
    # This check is independent of the inference. Only after the predictions,
    # check each claimed physical preparation against the actual hidden books.
    for i, u in enumerate(ring[:7]):
        page = bytes.fromhex(records[str(u)])
        sends = [w % 8 for w in page if w % 8 < 3]
        assert sends and sends[0] == doors[i]
        first = next((j for j, w in enumerate(page) if w % 8 >= 3), len(page))
        assert first == (0 if u % 2 else amounts[i//2])
        for slot, v in enumerate(chart[u][0]):
            issued = [q//8 for q in page if q % 8 == slot]
            receive = chart[v][1].index(u)+3
            received = [q//8 for q in bytes.fromhex(records[str(v)]) if q % 8 == receive]
            assert issued == received


def check_aliases():
    _, readers, rings, chart, _ = LAYOUT(5)
    ring = rings[1]
    units = ring[:7]
    observed = defaultdict(set)
    counts, openings = Counter(), set()
    common = None
    for amounts, doors, pages, shots, offers in load("aliases"):
        assert len(amounts) == 4 and len(doors) == 7
        assert set(amounts) <= set(range(4)) and set(doors) <= set(range(3))
        openings.add((tuple(amounts), tuple(doors)))
        ports, stream = passive(chart, ring, pages, 20)
        if common is None:
            common = stream
        assert stream == common == stream[:4]*5
        classes = INV["spectrum"](ports, stream[:10])
        bits = tuple(shot(chart, ring, readers[1], k, r, 2, test)
                     for (r, k), test in zip(product((0, 1), (3, 4)), shots, strict=True))
        counts[bits] += 1
        # The second source has no vote on the first source's forecast.
        possible = set().union(*(v for b, v in classes.items() if b[:2] == bits[:2]))
        if bits[0] != bits[1]:
            assert len(possible) == 1
            assert bits[2:] == bits[1::-1]
        else:
            assert len(possible) > 1

        # Open the hidden purchase reports only after making the forecast.
        assert set(map(int, offers)) == set(units)
        balances, hands = [], []
        for u in units:
            offer = offers[str(u)]
            balances.append(12-BILL(u, chart, offer))
            target = bytes.fromhex(offer[1][str(u)])[0] % 8
            start = next(chart[u][0].index(v) for v in units if v in chart[u][0])
            hands.append((target-start) % 3)
        report = tuple(balances), tuple(hands)
        assert report in possible and report in classes[bits]
        observed[bits].add(report)
        witness(chart, ring, pages, amounts, doors)
    assert len(openings) == 96
    assert counts == {(0, 0, 0, 0): 25, (0, 0, 1, 1): 12, (1, 1, 0, 0): 30,
                      (1, 1, 1, 1): 24, (0, 1, 1, 0): 3, (1, 0, 0, 1): 2}
    assert observed == classes


def check():
    check_rim()
    check_strobe()
    check_aliases()
    print("96 exterior work totals, two probes, matched grants and 96 independent starts")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()

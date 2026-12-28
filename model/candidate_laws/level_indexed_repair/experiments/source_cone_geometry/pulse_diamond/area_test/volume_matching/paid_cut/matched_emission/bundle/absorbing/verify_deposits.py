"""Audit unmarked mounted books and independently replay the single-unit exposures."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from read import CUT, MATERIAL, after_source, book, load  # noqa: E402

GATES = (312, 444, 724)
EMITTER = 434
DOSES = (1, 4, 16, 64, 128, 377, 378)


def audit_words(state, words, sink, grants):
    """Pair every issue and receipt by door and ordinal and balance every account."""
    issued, received, escaped = Counter(), Counter(), []
    balances = Counter(grants)
    for home, events in words.items():
        row = state[home]
        for word in events:
            assert 0 <= word < 6
            if word < 3:
                balances[home] -= 1
                issued[home, word] += 1
                if row["near"][word] == sink:
                    escaped.append([home, word, row["sent"][word] + issued[home, word]])
            else:
                balances[home] += 1
                sender = row["priority"][word - 3]
                side = state[sender]["near"].index(home)
                received[sender, side] += 1
    for (sender, side), count in issued.items():
        if state[sender]["near"][side] != sink:
            assert received[sender, side] == count
    assert all(issued[t] == count for t, count in received.items())
    assert all(value >= 0 for value in balances.values())
    assert sum(balances.values()) + len(escaped) == sum(grants.values())
    return balances, escaped


def trace(hand, sites, sink, donor, holds, words):
    """Advance one conserved unit, independently of the native tape."""
    home, touched = donor, False
    while home != sink and home not in holds:
        touched |= home == 3
        side = hand[home]
        hand[home] = (side + 1) % 3
        words[home].append(side)
        receiver = sites[home]["near"][side]
        if receiver != sink:
            words[receiver].append(3 + sites[receiver]["priority"].index(home))
        home = receiver
    return home, touched


def reachable_outlet(sites, sink):
    """Every finite cyclic walk terminates if every forwarding home can drain."""
    reverse = defaultdict(list)
    for h, row in sites.items():
        for dest in row["near"]:
            reverse[dest].append(h)
    seen = {sink, *GATES}
    queue = list(seen)
    while queue:
        for h in reverse[queue.pop()]:
            if h not in seen:
                seen.add(h)
                queue.append(h)
    assert set(sites) <= seen


def survey():
    archive = load(CUT / "nested_sources/books-202-1501.json.gz")
    light = load(MATERIAL / "paired-1501.json.gz")
    sites = {int(h): v for h, v in archive["sites"].items()}
    sink = archive["sink"]
    reachable_outlet(sites, sink)
    shutters = json.loads((HERE.parent / "records.json").read_text())["shutters"]
    assert tuple(pair[1][0] for pair in shutters) == GATES
    data = load(HERE / "books.json.gz")
    outlet = (*GATES, sink)
    results, openings, sequences, totals = {}, {}, {}, {}
    for arm, row in data.items():
        pre = after_source(sites, book(archive["modes"]["location"]["runs"][arm]["words"]))
        ready = after_source(pre, book(light[arm]["11+10"]))
        openings[arm] = {h: r["hand"] for h, r in ready.items()}
        hand = openings[arm].copy()
        state = ready
        for _, receiver in shutters:
            home, entry, credit = receiver
            assert ready[home]["credit"] >= credit
            assert ready[home]["credit"] + ready[home]["debit"] >= entry
        result = {"openingCredits": {h: ready[h]["credit"] for h in (*GATES, EMITTER)},
                  "aperturesAndCollector": {0: [0] * 4}}
        counts = Counter()
        seen = []
        encounters = []
        previous = 0
        for n in DOSES:
            words = book(row["stages"][str(n)])
            sample = defaultdict(bytearray)
            for pulse in range(previous + 1, n + 1):
                end, used3 = trace(hand, sites, sink, EMITTER, GATES, sample)
                counts[end] += 1
                seen.append(end)
                if used3:
                    encounters.append(pulse)
            assert words == sample
            balance, escaped = audit_words(state, words, sink, {EMITTER: n - previous})
            for gate in GATES:
                assert all(3 <= w <= 5 for w in words.get(gate, b""))
                assert balance[gate] == len(words.get(gate, b""))
            assert all(not amount for h, amount in balance.items() if h not in GATES)
            assert len(escaped) == seen[previous:n].count(sink)
            assert sum(counts.values()) == n
            if n == 378:
                result["unit378"] = {
                    "collectorIssues": escaped,
                    "gateTickets": [
                        [h, side, state[h]["sent"][side] + j]
                        for h, local in words.items() for side, payee in enumerate(state[h]["near"])
                        if payee in GATES for j in range(1, local.count(side) + 1)
                    ],
                }
            state = after_source(state, words)
            assert all(state[g]["debit"] == ready[g]["debit"] and
                       state[g]["credit"] - ready[g]["credit"] == counts[g] for g in GATES)
            result["aperturesAndCollector"][n] = [counts[h] for h in outlet]
            previous = n
        result["unit378"]["credit312"] = state[312]["credit"]
        sequences[arm] = seen
        result["firstTo3"] = min(encounters)
        auxiliary = 3 if arm == "10" else 0
        words = book(row["controls"]["ancillary"])
        sample = defaultdict(bytearray)
        end, _ = trace(hand, sites, sink, auxiliary, GATES, sample)
        assert sample == words
        audit_words(state, words, sink, {auxiliary: 1})
        counts[end] += 1
        totals[arm] = counts
        result["extraDonorAndOutlet"] = [auxiliary, end]
        direct = book(row["controls"]["directSpend"])
        audit_words(ready, direct, sink, Counter(GATES))
        for g in GATES:
            assert direct[g] == bytes([ready[g]["hand"]])
        assert sum(sum(w < 3 for w in words) for words in direct.values()) == 3
        bypass = book(row["controls"]["unmounted"])
        sample = defaultdict(bytearray)
        end, _ = trace(openings[arm].copy(), sites, sink, EMITTER, (), sample)
        assert sample == bypass and end == sink
        balance, escaped = audit_words(ready, bypass, sink, {EMITTER: 1})
        assert len(escaped) == 1 and not any(balance.values())
        result["unmountedCollectorIssue"] = escaped[0]
        results[arm] = result

    assert [h for h in sites if openings["10"][h] != openings["11"][h]] == [3]
    side = openings["10"][3]
    assert (side, openings["11"][3], sites[3]["near"][side]) == (2, 0, 0)
    repaired = openings["10"].copy()
    repaired[3] = (side + 1) % 3
    assert repaired == openings["11"]
    assert totals["10"] == totals["11"]
    assert min(i for i, (a,b) in enumerate(zip(sequences["10"], sequences["11"], strict=True), 1)
               if a != b) == 378
    assert [sequences[m][-1] for m in ("10", "11")] == [sink, 312]
    assert all(r["firstTo3"] == 123 for r in results.values())
    return {"outlets": outlet, "arms": results, "differentOpeningHands": [3],
            "equalizedTotals": [totals["10"][h] for h in outlet]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    readings = json.dumps(survey(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(readings)
    assert path.read_text() == readings
    print("Both native books verified, including the first distinct outlet at unit 378.")

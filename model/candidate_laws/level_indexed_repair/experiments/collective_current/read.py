"""Check the chronological path and all possible funding origins of the additional exit."""

import argparse
from collections import Counter, defaultdict
import gzip
from graphlib import TopologicalSorter
from itertools import pairwise
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "observer_trials"))
from geometry import decode, station_tracks


def data(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def unpack(opening, words):
    return {u: {**bank, "words": words.get(u, "")} for u, bank in opening.items()}


def advance_books(books):
    updated = {}
    for site, bank in books.items():
        counts = Counter(w & 7 for w in bytes.fromhex(bank["words"]))
        debits = sum(counts[n] for n in range(3))
        credits = sum(counts[n] for n in range(3, 6))
        updated[site] = dict(
            bank,
            credit=bank["credit"] + credits,
            debit=bank["debit"] + debits,
            sent=[n + counts[k] for k, n in enumerate(bank["sent"])],
            lastPaid=(bank["lastPaid"] + debits) % 3,
        )
    return updated


def book_order(books, sink):
    before, _ = decode(books, sink)
    events = list(TopologicalSorter(before).static_order())
    stamps = {}
    for home, track in station_tracks(books, set(events)).items():
        book = books[str(home)]
        credit = book["credit"]
        offset = credit + book["debit"]
        for i, event in enumerate(track, 1):
            credit += event[3]
            stamps[event] = (home, offset + i, credit)
    return events, stamps


def owners(books, events, grants, sink):
    # For each grant separately, membership means there exists an assignment
    # with its unit here. With at least two holdings it can either stay or go.
    stocks = Counter(grants)
    at = defaultdict(set)
    for i, u in enumerate(grants):
        at[u].add(i)
    issued = {}
    terminal = {}
    for event in events:
        u, side, _, receipt = event
        v = books[str(u)]["near"][side]
        if receipt:
            stocks[v] += 1
            at[v].update(issued[event[:3]])
        else:
            assert stocks[u] > 0 and at[u]
            issued[event[:3]] = at[u].copy()
            stocks[u] -= 1
            if stocks[u] == 0:
                at[u].clear()
            if v == sink:
                terminal[event] = issued[event[:3]]
    assert not any(stocks.values())
    return issued, terminal


def all_attributions(books, events, grants, sink):
    # Independent joint check. A label's location is a station, an in-flight
    # ticket or a terminal ticket. The bookkeeping labels are never transmitted.
    states = {tuple(grants)}
    for e in events:
        u, side, _, receipt = e
        v = books[str(u)]["near"][side]
        ticket = e[:3]
        if receipt:
            assert all(s.count(ticket) == 1 for s in states)
            states = {tuple(v if a == ticket else a for a in s) for s in states}
        else:
            assert all(u in s for s in states)
            states = {
                s[:i] + (ticket,) + s[i + 1 :]
                for s in states
                for i, a in enumerate(s)
                if a == u
            }
    assert all(books[str(t[0])]["near"][t[1]] == sink for s in states for t in s)
    return states


def check_one(case, reference, record, detailed=False):
    opening, sink = case["opening"], case["sink"]
    base = reference["base"]
    full = base + [record["source"]]
    b = unpack(opening, reference["reference"])
    joint = unpack(opening, record["joint"])
    tail = unpack(advance_books(b), record["serial"])
    old, _ = book_order(b, sink)
    actual, clock = book_order(joint, sink)
    serial, _ = book_order(tail, sink)
    assert set(old).isdisjoint(serial) and set(actual) == set(old) | set(serial)
    extra = set(serial)
    projected = [e for e in actual if e in extra]
    assert projected == serial
    assert not serial[0][3] and serial[0][0] == record["source"]
    for a, e in pairwise(serial):
        assert e[3] != a[3]
        if e[3]:
            assert a[:3] == e[:3]
        else:
            assert clock[a][0] == clock[e][0] and clock[a][1] < clock[e][1]
    end = serial[-1]
    assert not end[3] and joint[str(end[0])]["near"][end[1]] == sink
    issued, terminals = owners(joint, actual, full, sink)
    possible = terminals[end]
    marker = len(base)
    grade = (
        "forced"
        if possible == {marker}
        else "possible"
        if marker in possible
        else "excluded"
    )
    cash, balance = Counter(full), Counter([record["source"]])
    empty = []
    for e in actual:
        u, entry, credit = clock[e]
        change = 1 if e[3] else -1
        cash[u] += change
        balance[u] += change * int(e in extra)
        assert cash[u] >= 0 and balance[u] in (0, 1)
        if balance[u] and not cash[u]:
            empty.append([u, entry, credit, *e])
    assert not any(cash.values()) and not any(balance.values())
    result = dict(
        seed=case["seed"],
        base=base,
        source=record["source"],
        additionalPayments=(len(serial) + 1) // 2,
        outcome=grade,
        additionalExit=[*end[:3], *clock[end][1:]],
        possibleGrantIndices=sorted(possible),
        emptyStationCuts=len(empty),
    )
    if detailed:
        assignments = all_attributions(joint, actual, full, sink)
        assert possible == {
            i for s in assignments for i, t in enumerate(s) if t == end[:3]
        }
        possible_physical = [e for e in actual if not e[3] and marker in issued[e[:3]]]
        assert all(issued[e[:3]] == {marker} for e in possible_physical)
        assert {s[-1] for s in assignments} == {possible_physical[-1][:3]}
        result.update(
            actualFundingPath=[list(e[:3]) for e in possible_physical],
            causalCurrent=[list(e[:3]) for e in serial if not e[3]],
            physicalExit=[
                *possible_physical[-1][:3],
                *clock[possible_physical[-1]][1:],
            ],
            possibleNumberAssignments=len(assignments),
            emptyExamples=empty,
        )
    return result


def report():
    scans = []
    charts = []
    outlet_sets = []
    for case in data(HERE / "books.json.gz"):
        for j, ref in enumerate(case["references"]):
            for a in ref["scans"]:
                result = check_one(case, ref, a, case["seed"] == 1901 and j > 0)
                if j == 0:
                    scans.append(result)
                elif case["seed"] == 1901:
                    charts.append(result)
                    joint = unpack(case["opening"], a["joint"])
                    events, _ = book_order(joint, case["sink"])
                    outlet_sets.append(
                        {
                            e[:3]
                            for e in events
                            if not e[3]
                            and joint[str(e[0])]["near"][e[1]] == case["sink"]
                        }
                    )
    assert len(scans) == 76 and len(charts) == 2
    before, after = outlet_sets
    assert len(before) == len(after) == 4
    assert after - before == {(32, 1, 24)} and before - after == {(36, 1, 24)}
    relocation = dict(
        gained=sorted(after - before),
        lost=sorted(before - after),
        netCount=len(after) - len(before),
    )
    return dict(
        equalDoseControl=relocation,
        scan=scans,
        countByAttribution=dict(Counter(r["outcome"] for r in scans)),
        calibratedCharts=charts,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    r = report()
    path = HERE / "readings.json"
    raw = json.dumps(r, indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        r["countByAttribution"],
        [(q["additionalExit"], q["physicalExit"]) for q in r["calibratedCharts"]],
    )

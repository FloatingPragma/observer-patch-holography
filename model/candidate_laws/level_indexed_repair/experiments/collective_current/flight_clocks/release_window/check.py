"""Recover the moving excess, local work and permissible clock counts from paid words."""

import argparse
from collections import Counter, defaultdict, deque
from graphlib import TopologicalSorter
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement, groupby
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "bracketed_ticks"))
from witness import decode, positions

RETURNS = [(51, 2, j) for j in (582, 583, 584)]


def unpack(record, opening):
    return {u: dict(opening[u], words=suffix) for u, suffix in record["words"].items()}


def excess_flight(raw, issues, receipts, earlier, sink):
    pending = defaultdict(deque)
    additions = set(issues) - set(earlier)
    assert set(earlier) <= set(issues)
    for ticket in sorted(additions, key=issues.get):
        pending[ticket[0]].append(ticket)
    u = 51
    route = []
    while u != sink:
        ticket = pending[u].popleft()
        route.append(ticket)
        u = raw[str(u)]["near"][ticket[1]]
        if u != sink:
            assert receipts[ticket][0] == u
            # At the receiving station, its next additional issue follows intake.
            assert pending[u] and receipts[ticket][1] < issues[pending[u][0]][1]
    assert len(route) == len(additions)
    return route


def local_work(raw, issue, local, gate):
    site = 51
    book = raw[str(site)]
    start = book["credit"] + book["debit"]
    balance = int(gate == start)
    readings = {}
    for entry, byte in enumerate(bytes.fromhex(book["words"]), start + 1):
        ticket = local[site, entry]
        before = balance
        balance += 1 if byte % 8 >= 3 else -1
        assert balance >= 0
        if ticket in RETURNS and issue[ticket] == (site, entry):
            readings[ticket] = [before, balance]
        if gate == entry:
            balance += 1
    assert balance == 0
    return [readings[k] for k in RETURNS]


def possible_funders(raw, parents, local, issues, admission):
    # A ticket has one payer. Each possible origin is tested individually.
    balance = Counter()
    retained = defaultdict(set)
    by_ticket = {}
    later = set()
    for u, entry in admission.items():
        header = raw[str(u)]
        if entry == header["credit"] + header["debit"]:
            balance[u] += 1
            retained[u].add(u)
        else:
            later.add((u, entry))
    for event in TopologicalSorter(parents).static_order():
        u, _ = event
        key = local[event]
        if issues[key] == event:
            assert balance[u] > 0
            by_ticket[key] = sorted(retained[u])
            balance[u] -= 1
            if not balance[u]:
                retained[u].clear()
        else:
            balance[u] += 1
            retained[u].update(by_ticket[key])
        if event in later:
            balance[u] += 1
            retained[u].add(u)
    assert not any(balance.values())
    return by_ticket


def precedes(predecessors, start, targets):
    visited = {start}
    todo = [start]
    while todo:
        for parent in predecessors.get(todo.pop(), ()):
            if parent not in visited:
                visited.add(parent)
                todo.append(parent)
    return len(visited.intersection(targets))


def allowed_counts(before, after, observations, ticks):
    # An ordering of these two chains extends to the full graph exactly when
    # it respects their inherited comparisons.
    bounds = [
        (precedes(before, e, ticks), len(ticks) - precedes(after, e, ticks))
        for e in observations
    ]
    pairs = set()
    for placement in combinations_with_replacement(range(len(ticks) + 1), 3):
        if all(lo <= n <= hi for n, (lo, hi) in zip(placement, bounds)):
            a, b, c = placement
            pairs.add((b - a, c - b))
    assert pairs
    return sorted(pairs)


def compare(archive, dark, exposed, cross_check):
    reference = unpack(dark, archive["opening"])
    earlier = decode(reference)[0]
    rows = []
    first_path = None
    for case in exposed:
        raw = unpack(case, archive["opening"])
        issues, receipts, parents, credit, words, local = decode(raw)
        gate = case["release"][0]
        route = excess_flight(raw, issues, receipts, earlier, archive["sink"])
        if first_path is None:
            first_path = [(k, issues[k], credit[issues[k]]) for k in route]
        else:
            assert [(k, issues[k], credit[issues[k]]) for k in route] == first_path
        assert len(route) == 142
        returns = [p for p in case["receipts"]["72"] if tuple(p["ticket"]) in RETURNS]
        assert [tuple(p["ticket"]) for p in returns] == RETURNS
        ticks = sorted(e for e in receipts.values() if e[0] == 0)
        for station in case["receipts"]:
            all_intakes = sorted(e for e in receipts.values() if e[0] == int(station))
            packets = case["receipts"][station]
            assert [list(local[t]) for t in all_intakes] == [
                p["ticket"] for p in packets
            ]
            assert [words[t] for t in all_intakes] == [p["word"] for p in packets]
            assert [t[1] for t in all_intakes] == [p["entry"] for p in packets]
        admission = {
            49: raw["49"]["credit"] + raw["49"]["debit"],
            72: case["referenceRelease"][0],
            51: gate,
        }
        funders = possible_funders(raw, parents, local, issues, admission)
        work = local_work(raw, issues, local, gate)
        assert work == [[1, 0]] * 3
        views = {}
        successors = defaultdict(list)
        for event, causes in parents.items():
            for cause in causes:
                successors[cause].append(event)
        for role, index in (("issue", issues), ("receipt", receipts)):
            events = [index[k] for k in RETURNS]
            intervals = allowed_counts(parents, successors, events, ticks)
            if cross_check:
                assert intervals == positions(parents, events, ticks)
            views[role] = dict(
                entries=[e[1] for e in events],
                credits=[credit[e] for e in events],
                adaIntervals=intervals,
            )
        for k, packet in zip(RETURNS, returns):
            e = receipts[k]
            assert e == (72, packet["entry"]) and words[e] == packet["word"]
        station_event = (34, 3872)
        station_key = local.get(station_event)
        forecast = "abstains"
        observed = views["receipt"]["adaIntervals"]
        if (
            station_key in receipts
            and receipts[station_key] == station_event
            and credit[station_event] == 1935
        ):
            if station_key[0] == 53:
                forecast = "forces 0,3"
            elif station_key[0] == 57:
                forecast = "allows 0,0"
        correct = {
            "abstains": None,
            "forces 0,3": observed == [(0, 3)],
            "allows 0,0": (0, 0) in observed,
        }[forecast]
        fourth = dict(
            ticket=station_key,
            credit=credit.get(station_event),
            entry=station_event,
            payerEntry=issues.get(station_key),
            forecast=forecast,
            correct=correct,
        )
        rows.append(
            dict(
                gate=case["gate"],
                release=case["release"],
                referenceRelease=case["referenceRelease"],
                clocks=views,
                observer34=fourth,
                work=work,
                possibleFundersOfAdaTicks=[funders[local[t]] for t in ticks],
                adaJournalSame=case["journalHashes"]["0"] == dark["journalHashes"]["0"],
                adaReceiptsSame=case["receipts"]["0"] == dark["receipts"]["0"],
                serialLocalBooksAndArrivals={
                    u: (
                        case["journalHashes"][u] == exposed[-1]["journalHashes"][u]
                        and case["receipts"][u] == exposed[-1]["receipts"][u]
                    )
                    for u in ("0", "51", "72")
                },
                deliveredClockMarks=[p["marks"] for p in returns],
                receivedPayloads=[p["word"] // 8 for p in returns],
            )
        )
    differing = sorted(
        int(u)
        for u in set(exposed[-2]["words"]) | set(exposed[-1]["words"])
        if exposed[-2]["words"].get(u, "") != exposed[-1]["words"].get(u, "")
    )
    return dict(
        referenceRelease=dark["referenceRelease"],
        darkAdaJournal=dark["journalHashes"]["0"],
        changedBooksAtFinalLocalGate=differing,
        sameDepartures=len(first_path),
        routeAndDepartureSHA256=sha256(json.dumps(first_path).encode()).hexdigest(),
        cases=rows,
    )


def run(held, cross_check):
    path = HERE / ("held-books.json.gz" if held else "books.json.gz")
    archive = json.loads(gzip.decompress(path.read_bytes()))
    groups = [
        list(g)
        for _, g in groupby(archive["cases"], key=lambda r: r["referenceRelease"])
    ]
    runs = [compare(archive, group[0], group[1:], cross_check) for group in groups]
    assert len({r["routeAndDepartureSHA256"] for r in runs}) == 1
    return runs


def grid():
    opening = {}
    by_setting = defaultdict(dict)
    files = ["books", "held-books", *(f"extra-{j}" for j in range(3484, 3488))]
    for name in files:
        archive = json.loads(gzip.decompress((HERE / f"{name}.json.gz").read_bytes()))
        for u, header in archive["opening"].items():
            assert opening.setdefault(u, header) == header
        for case in archive["cases"]:
            date = (
                int(name[6:])
                if name.startswith("extra-")
                else case["referenceRelease"][0]
            )
            assert by_setting[date].setdefault(case["gate"], case) == case
    rows = []
    totals = Counter()
    common_route = None
    for date, group in sorted(by_setting.items()):
        assert set(group) == {*range(3477, 3484), "cleared", "dark"}
        exposed = [
            group[j]
            for j in [*range(3477, 3484), "cleared"]
            if not group[j].get("missed")
        ]
        record = compare(
            dict(opening=opening, sink=archive["sink"]), group["dark"], exposed, False
        )
        if common_route is None:
            common_route = record["routeAndDepartureSHA256"]
        assert record["routeAndDepartureSHA256"] == common_route
        for r in record["cases"]:
            fourth = r["observer34"]
            verdict = (
                "abstention"
                if fourth["correct"] is None
                else ("correct" if fourth["correct"] else "failed")
            )
            totals[verdict] += 1
            rows.append(
                dict(
                    reference=date,
                    gate=r["gate"],
                    release=r["release"],
                    referenceRelease=r["referenceRelease"],
                    observer34=fourth,
                    observedAdaIntervals=r["clocks"]["receipt"]["adaIntervals"],
                    adaBookAndArrivalsMatchDark=r["adaJournalSame"]
                    and r["adaReceiptsSame"],
                    possibleFundersOfAdaTicks=r["possibleFundersOfAdaTicks"],
                )
            )
        for j, case in group.items():
            if case.get("missed"):
                totals["unreached"] += 1
                rows.append(
                    dict(
                        reference=date,
                        gate=j,
                        release=case["release"],
                        referenceRelease=case["referenceRelease"],
                        finalVersions=case["finalVersions"],
                    )
                )
    assert sum(totals.values()) == len(rows) == 40
    return dict(totals=dict(totals), routeAndDepartureSHA256=common_route, cases=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--held", action="store_true")
    group.add_argument("--grid", action="store_true")
    parser.add_argument(
        "--cross-check",
        action="store_true",
        help="Also test each placement on the full event graph.",
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = grid() if args.grid else run(args.held, args.cross_check)
    raw = json.dumps(result, indent=2) + "\n"
    name = (
        "grid.json"
        if args.grid
        else ("held-readings.json" if args.held else "readings.json")
    )
    path = HERE / name
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    if args.grid:
        print(result["totals"])
    else:
        for series in result:
            for r in series["cases"]:
                print(
                    series["referenceRelease"],
                    r["gate"],
                    r["observer34"],
                    r["clocks"]["receipt"]["adaIntervals"],
                )

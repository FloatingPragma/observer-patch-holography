"""Compare local issue and arrival stamps against a cleared reference."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from predict import closing_counts, digest, forecast
from read import advance_books, book_order, data, unpack


def unit_at_issue(events, stamps, extraordinary, initial, delayed):
    available = Counter(initial)
    checked = 0
    for event in events:
        home, entry, _ = stamps[event]
        if event[3]:
            available[home] += 1
        else:
            if event in extraordinary:
                assert available[home] == 1
                checked += 1
            assert available[home] > 0
            available[home] -= 1
        if delayed == (home, entry):
            available[home] += 1
    assert not any(available.values())
    return checked


def compare(
    reference,
    joint,
    sink,
    source,
    initial,
    delayed=None,
    pilot=None,
    serial=None,
    enrolled_tickets=None,
):
    old, _ = book_order(reference, sink)
    events, stamps = book_order(joint, sink)
    ordinary = set(old)
    assert ordinary <= set(events)
    extra = [event for event in events if event not in ordinary]
    assert extra and len(extra) % 2 == 1 and extra[0][0] == source
    work_checks = unit_at_issue(events, stamps, set(extra), initial, delayed)
    if serial is not None:
        path, solo_stamps = book_order(serial, sink)
        assert path == extra
    ordinary_inputs, ordinary_outputs = Counter(), Counter()
    for e in old:
        site, side, _, received = e
        if received:
            ordinary_inputs[reference[str(site)]["near"][side]] += 1
        else:
            ordinary_outputs[site] += 1

    arrivals, departures = Counter(), Counter()
    forecasted, delays, arrival = [], [], None
    repeated = 0
    for i, e in enumerate(extra):
        site, side, _, received = e
        assert received == i % 2
        home, entry, credit = stamps[e]
        if received:
            assert e[:3] == extra[i - 1][:3]
            assert joint[str(site)]["near"][side] == home
            arrivals[home] += 1
            arrival = (home, entry, credit)
            continue
        departures[site] += 1
        book = joint[str(site)]
        expected_credit = book["credit"] + ordinary_inputs[site] + arrivals[site]
        expected_entry = (
            expected_credit + book["debit"] + ordinary_outputs[site] + departures[site]
        )
        assert (site, expected_entry, expected_credit) == stamps[e]
        if serial is not None:
            assert stamps[e] == solo_stamps[e]
        forecasted.append([*e[:3], expected_entry, expected_credit])
        if arrival is None:
            continue
        here, arrived_entry, arrived_credit = arrival
        assert here == site
        since_arrival = credit - arrived_credit
        intervening = entry - arrived_entry - 1
        assert 0 <= since_arrival <= intervening
        if serial is not None:
            assert solo_stamps[extra[i - 1]] == (
                site,
                expected_entry - 1,
                expected_credit,
            )
        if departures[site] > 1:
            repeated += 1
            assert intervening == 0
        if intervening:
            delays.append(
                dict(
                    site=site,
                    arrival=list(extra[i - 1][:3]),
                    departure=list(e[:3]),
                    jointArrival=[arrived_entry, arrived_credit],
                    issue=[entry, credit],
                    serialArrival=[expected_entry - 1, expected_credit],
                )
            )
    assert joint[str(extra[-1][0])]["near"][extra[-1][1]] == sink
    if pilot is not None:
        assert forecasted == pilot
    if enrolled_tickets is not None:
        assert digest([step[:3] for step in forecasted]) == enrolled_tickets
    assert work_checks == len(forecasted)
    return dict(
        issues=len(forecasted),
        internalArrivals=len(forecasted) - 1,
        repeatedArrivals=repeated,
        issuesSHA256=digest(forecasted),
        delays=delays,
    )


def small(case, frozen=None):
    rows = []
    for ref in case["references"]:
        reference = unpack(case["opening"], ref["reference"])
        closed = closing_counts(case["opening"], ref["reference"])
        for scan in ref["scans"]:
            source = scan["source"]
            predicted = (
                frozen[str(source)]
                if frozen is not None
                else forecast(closed, case["sink"], source)
            )
            result = compare(
                reference,
                unpack(case["opening"], scan["joint"]),
                case["sink"],
                source,
                [*ref["base"], source],
                pilot=predicted,
                serial=unpack(advance_books(reference), scan["serial"]),
            )
            rows.append(
                dict(seed=case["seed"], base=ref["base"], donor=source, **result)
            )
    return rows


def bounded():
    notes = json.loads((HERE.parent / "flight.json").read_bytes())
    archive = HERE.parents[1] / "flight_detection/books.json.gz"
    assert sha256(archive.read_bytes()).hexdigest() == notes["sourceSHA256"]
    record = data(archive)
    rows = []
    for case in notes["comparisons"]:
        one = record["arms"][case["reference"]]["local"]
        arm = record["arms"][case["joint"]]
        joint = arm["local"]
        for u, book in one.items():
            assert all(v == joint[u][k] for k, v in book.items() if k != "words")
        # These five pre-existing paths enrolled the paid ticket identities.
        # Their books include preflight counters at every participating station.
        initial = [49] + ([] if arm["reference"] is None else [arm["reference"]])
        pulse = arm["pulse"]
        delayed = None if pulse is None else (pulse["home"], pulse["afterEntry"])
        result = compare(
            one,
            joint,
            record["sink"],
            case["addedAt"],
            initial,
            delayed,
            enrolled_tickets=case["orderedTicketSHA256"],
        )
        assert result["issues"] == case["causalExcessTransfers"]
        rows.append(dict(joint=case["joint"], reference=case["reference"], **result))
    return rows


def totals(rows):
    gaps = [d for row in rows for d in row["delays"]]
    return dict(
        comparisons=len(rows),
        issues=sum(r["issues"] for r in rows),
        arrivals=sum(r["internalArrivals"] for r in rows),
        repeatedArrivals=sum(r["repeatedArrivals"] for r in rows),
        arrivalsEarlierByEntry=len(gaps),
        arrivalsEarlierByCredit=sum(d["issue"][1] > d["jointArrival"][1] for d in gaps),
        comparisonsWithCreditWait=sum(
            any(d["issue"][1] > d["jointArrival"][1] for d in row["delays"])
            for row in rows
        ),
    )


def run():
    archived = [r for case in data(HERE.parent / "books.json.gz") for r in small(case)]
    raw = gzip.decompress((HERE / "held-forecast.json.gz").read_bytes())
    frozen = json.loads(raw)
    flights = data(HERE / "held-flights.json.gz")
    assert flights["forecastSHA256"] == sha256(raw).hexdigest()
    assert [s["source"] for s in flights["scans"]] == list(range(38))
    held = small(
        dict(frozen, references=[dict(frozen, scans=flights["scans"])]), frozen["paths"]
    )
    groups = dict(archivedLevel0=archived, heldLevel0=held, bounded202=bounded())
    return dict(groups={k: totals(v) for k, v in groups.items()}, comparisons=groups)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions enabled")
    report = run()
    raw = json.dumps(report, separators=(",", ":")).encode()
    path = HERE / "results.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(json.dumps(report["groups"], indent=2))

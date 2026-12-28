"""Read repeated same-door issues on each finite excess-current flight."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import pairwise
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import book_order, data, unpack


def small_cases(case):
    for ref in case["references"]:
        reference = unpack(case["opening"], ref["reference"])
        for s in ref["scans"]:
            yield (dict(seed=case["seed"], base=ref["base"], donor=s["source"]),
                   reference, unpack(case["opening"], s["joint"]), case["sink"])


def groups():
    older = data(HERE.parent / "books.json.gz")
    yield "complete0", (trial for case in older for trial in small_cases(case))
    fp = gzip.decompress((HERE / "held-forecast.json.gz").read_bytes())
    pilot, held = json.loads(fp), data(HERE / "held-flights.json.gz")
    assert sha256(fp).hexdigest() == held["forecastSHA256"]
    yield "held0", small_cases(dict(pilot, references=[dict(pilot, scans=held["scans"])]))
    bounded = data(HERE.parents[1] / "flight_detection" / "books.json.gz")
    comparisons = json.loads((HERE.parent / "flight.json").read_bytes())["comparisons"]
    arms = bounded["arms"]
    yield "bounded202", (
        (dict(reference=r["reference"], joint=r["joint"], donor=r["addedAt"]),
         arms[r["reference"]]["local"], arms[r["joint"]]["local"], bounded["sink"])
        for r in comparisons)


def read_flight(reference, joint, sink):
    old, _ = book_order(reference, sink)
    order, stamp = book_order(joint, sink)
    ordinary = set(old)
    marked = [event for event in order if event not in ordinary]
    assert len(marked) % 2 == 1 and marked[0][3] == 0
    exits = defaultdict(list)
    previous = {}
    marked_arrivals = Counter()
    for index, issue in enumerate(marked[::2]):
        u, side, ordinal, received = issue
        assert not received
        _, entry, credit = stamp[issue]
        v = joint[str(u)]["near"][side]
        arrival = None
        if v != sink:
            intake = marked[2*index+1]
            assert intake == (u, side, ordinal, 1) and stamp[intake][0] == v
            arrival = list(stamp[intake][1:])
            marked_arrivals[v] += 1
            assert marked[2*index+2][0] == v
        else:
            assert 2*index == len(marked)-1
        if u in previous:
            last_side, last_entry, last_credit = previous[u]
            assert (side, entry, credit) == ((last_side+1) % 3, last_entry+2, last_credit+1)
            # Exactly one intervening entry, an intake matched to this path.
            actual = marked[2*index-1]
            assert actual[3] == 1 and stamp[actual] == (u, entry-1, credit)
        previous[u] = (side, entry, credit)
        exits[u, side].append(dict(ordinal=ordinal, leg=index+1, entry=entry,
                                   credit=credit, payee=v, receipt=arrival,
                                   payeeMarkedIntakes=marked_arrivals[v]))
    for rows in exits.values():
        for a, b in pairwise(rows):
            assert b["ordinal"] == a["ordinal"]+1
            assert b["entry"] == a["entry"]+6 and b["credit"] == a["credit"]+3
    return exits


def survey(cases):
    count = Counter()
    h = Counter()
    repeated = Counter()
    longest = None
    short = None
    comparator = None
    for setting, ref, joint, sink in cases:
        exits = read_flight(ref, joint, sink)
        length = sum(map(len, exits.values()))
        count["flights"] += 1
        count["issues"] += length
        visits = Counter()
        for (u, side), rows in sorted(exits.items()):
            visits[u] += len(rows)
            h[len(rows)] += 1
            if longest is None or len(rows) > len(longest["exits"]):
                longest = dict(setting=setting, site=u, door=side, exits=rows)
            for a, b, c in zip(rows, rows[1:], rows[2:]):
                first_gap = b["receipt"][1] - a["receipt"][1]
                next_gap = c["receipt"][1] - b["receipt"][1]
                self_timed = all(y["receipt"][1]-x["receipt"][1] ==
                                 y["payeeMarkedIntakes"]-x["payeeMarkedIntakes"]
                                 for x,y in ((a,b),(b,c)))
                if first_gap != next_gap and self_timed and comparator is None:
                    rate = Fraction(c["receipt"][1]-a["receipt"][1],
                                    c["credit"]-a["credit"])
                    residuals = [x["receipt"][1]-rate*x["credit"] for x in (a,b,c)]
                    spread = max(residuals)-min(residuals)
                    assert rate > 0 and 2*spread == abs(next_gap-first_gap)
                    comparator = dict(setting=setting, site=u, door=side, payee=a["payee"],
                                      exits=[a,b,c], payeeCreditGaps=[first_gap,next_gap],
                                      minimumTransitSpread=str(spread), attainingRate=str(rate))
        max_count = max(map(len, exits.values()))
        for k in range(2, 6):
            repeated[k] += max_count >= k
        for n in visits.values():
            count["successiveStationDepartures"] += n-1
        if length == 1:
            count["oneIssueFlights"] += 1
            if short is None:
                (u, side), rows = next(iter(exits.items()))
                short = dict(setting=setting, site=u, door=side, exit=rows[0])
    return dict(totals=dict(count), siteDoorFlightsByMultiplicity=dict(sorted(h.items())),
                flightsWithAtLeastKExits=dict(repeated), longest=longest,
                oneIssueExample=short, unequalPartnerGaps=comparator)


def run():
    return {name: survey(cases) for name, cases in groups()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    results = run()
    raw = json.dumps(results, indent=2) + "\n"
    target = HERE / "returns.json"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    for key, result in results.items():
        print(key, result["totals"], result["siteDoorFlightsByMultiplicity"],
              result["flightsWithAtLeastKExits"])

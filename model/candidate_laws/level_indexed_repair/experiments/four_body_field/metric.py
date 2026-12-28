"""Verify proposed spacetime charts from native books, using only exact arithmetic."""

import argparse
import gzip
from hashlib import sha256
from collections import Counter
from fractions import Fraction
from graphlib import TopologicalSorter
from itertools import combinations, pairwise
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(arm):
    parents, tracks, payload, credits = {}, {}, {}, {}
    for station, bank in arm["books"].items():
        u = int(station)
        outs = bank["sent"].copy()
        ins = Counter()
        credit = bank["credit"]
        tracks[u] = []
        for word in bytes.fromhex(bank["words"]):
            op = word & 7
            if op < 3:
                outs[op] += 1
                event = (u, op, outs[op], 0)
            else:
                assert op < 6
                payer = bank["priority"][op - 3]
                send_bank = arm["books"][str(payer)]
                side = send_bank["near"].index(u)
                ins[payer, side] += 1
                event = (payer, side, send_bank["sent"][side] + ins[payer, side], 1)
                credit += 1
            assert event not in parents
            previous = tracks[u][-1:]
            parents[event] = previous + ([(*event[:3], 0)] if event[3] else [])
            tracks[u].append(event)
            payload[event] = word >> 3
            credits[event] = credit
    for e in parents:
        if e[3]:
            assert payload[e] == payload[(*e[:3], 0)]
    return parents, {u: log for u, log in tracks.items() if log}, credits


def interval(x, y):
    d = [b - a for a, b in zip(x, y)]
    return d[0] * d[0] - sum(v * v for v in d[1:])


def relative_times(track):
    # Each installed receipt is one tick. Interpolate other local entries
    # strictly between adjacent receipts; the cut’s fractional tails are free.
    hits = [i for i, e in enumerate(track) if e[3]]
    boundaries = [-1] + hits + [len(track)]
    times = {}
    for k, (a, b) in enumerate(pairwise(boundaries)):
        for j in range(a + 1, min(b + 1, len(track))):
            times[track[j]] = k - 1 + Fraction(j - a, b - a)
    return times


def check(arm, witness):
    parents, tracks, credits = read(arm)
    pts = {
        tuple(e): x
        for e, x in zip(witness["events"], witness["integerCoordinates"], strict=True)
    }
    assert pts.keys() == parents.keys() and all(
        isinstance(v, int) for x in pts.values() for v in x
    )
    assert all(len(x) == witness["dimension"] + 1 for x in pts.values())
    past = {}
    for e in TopologicalSorter(parents).static_order():
        past[e] = set(parents[e]).union(*(past[x] for x in parents[e]))
    pos, inc, mind = 0, 0, None
    for a, b in combinations(pts, 2):
        d = interval(pts[a], pts[b])
        mind = min(abs(d), mind) if mind is not None else abs(d)
        if a in past[b] or b in past[a]:
            pos += 1
            assert d > 0 and (pts[b][0] > pts[a][0]) == (a in past[b])
        else:
            inc += 1
            assert d < 0
    assert (pos, inc, mind) == (
        witness["properPairs"],
        witness["incomparable"],
        witness["minimumSignedIntervalSquared"],
    )
    # Piecewise accelerated interpolation at fixed event coordinates: offset
    # the midpoint in a unit spatial direction perpendicular to its spatial
    # chord, by squared distance (s²−τ²)/4. Each half is future timelike.
    ticks = pieces = working_payments = terminal = ambiguous = holding_segments = 0
    peak = 0
    collectors = Counter()
    for u, track in tracks.items():
        marks = relative_times(track)
        rec = [e for e in track if e[3]]
        for x, y in pairwise(rec):
            assert credits[y] == credits[x] + 1 and marks[y] - marks[x] == 1
            ticks += 1
        balance = arm["plan"].count(u)
        for i, x in enumerate(track):
            if x[3]:
                balance += 1
            else:
                assert balance > 0
                ambiguous += int(balance > 1)
                balance -= 1
                paid_to = arm["books"][str(u)]["near"][x[1]]
                y = (*x[:3], 1)
                assert (y in parents) == (paid_to != arm["sink"])
                if y in pts:
                    assert pts[y][0] > pts[x][0] and interval(pts[x], pts[y]) > 0
                    working_payments += 1
                else:
                    terminal += 1
                    collectors[u] += 1
            peak = max(peak, balance)
            if i + 1 < len(track):
                y = track[i + 1]
                tau = marks[y] - marks[x]
                chord2 = interval(pts[x], pts[y])
                offset2 = (chord2 - tau * tau) / 4
                delta = [q - p for p, q in zip(pts[x][1:], pts[y][1:])]
                normal = (
                    [-delta[1], delta[0]] + [0] * (len(delta) - 2)
                    if delta[0] or delta[1]
                    else [1] + [0] * (len(delta) - 1)
                )
                assert any(normal) and sum(a * b for a, b in zip(delta, normal)) == 0
                assert (
                    tau > 0
                    and offset2 > 0
                    and Fraction(chord2, 4) - offset2 == tau * tau / 4
                )
                pieces += 1
                holding_segments += int(balance > 0)
        assert balance == 0
    assert terminal == sum(arm["plan"].count(u) for u in tracks) == len(arm["plan"])
    outlet_counts = [collectors[u] for u in range(32, 38)]
    assert outlet_counts == arm["outletCounts"]
    return dict(
        seed=arm["seed"],
        grants=arm["plan"],
        outletCounts=outlet_counts,
        spatialCoordinates=witness["dimension"],
        recordedEvents=len(pts),
        stations=len(tracks),
        timelikePairs=pos,
        spacelikePairs=inc,
        minAbsoluteIntervalSquared=mind,
        observerSegments=pieces,
        wholeClockTicks=ticks,
        workingPayments=working_payments,
        terminalDebits=terminal,
        occupiedObserverSegments=holding_segments,
        nonuniqueFundingIssues=ambiguous,
        maximumLocalSurplusAfterEntry=peak,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="Regenerate the derived summary."
    )
    parser.add_argument(
        "--triples",
        action="store_true",
        help="Verify the two single-donor three-unit episodes.",
    )
    args = parser.parse_args()
    prefix = "triple-" if args.triples else ""
    books_path = HERE / (prefix + "records.json.gz")
    charts_path = HERE / (prefix + "charts.json.gz")
    records = json.loads(gzip.decompress(books_path.read_bytes()))
    archive = json.loads(gzip.decompress(charts_path.read_bytes()))
    arms = {(a["seed"], tuple(a["plan"])): a for a in records}
    charts = {(w["seed"], tuple(w["plan"])): w for w in archive}
    assert (
        len(arms)
        == len(charts)
        == len(records)
        == len(archive)
        == (2 if args.triples else 4)
        and arms.keys() == charts.keys()
    )
    summary = dict(
        booksSHA256=sha256(books_path.read_bytes()).hexdigest(),
        chartsSHA256=sha256(charts_path.read_bytes()).hexdigest(),
        convention="Coordinate order t,x,y[,z], metric signature +−−[−], c=1. The scale is supplied. A two-spatial-coordinate witness extends by a zero third coordinate.",
        localClock="One unit of proper time per complete receipt interval on a given station's clock. Fractional times of intervening debits and the accelerated paths are fitted.",
        arms=[check(arms[k], charts[k]) for k in sorted(arms)],
    )
    output = json.dumps(summary, ensure_ascii=False, indent=2) + "\n"
    target = HERE / (prefix + "metric-summary.json")
    if args.write:
        target.write_text(output)
    else:
        assert target.read_text() == output
    for row in summary["arms"]:
        print(
            row["seed"],
            row["grants"],
            row["recordedEvents"],
            "events,",
            row["timelikePairs"],
            "timelike,",
            row["spacelikePairs"],
            "spacelike,",
            row["wholeClockTicks"],
            "complete receipt intervals,",
            row["spatialCoordinates"],
            "spatial coordinates",
        )


if __name__ == "__main__":
    main()

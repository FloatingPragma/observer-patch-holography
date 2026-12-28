"""Read the identified body's same-station meetings and certify conditional geometry bounds."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
TRIALS = HERE.parents[1] / "observer_trials"
sys.path[:0] = [str(HERE), str(TRIALS)]
import tickets  # noqa: E402
import geometry  # noqa: E402
from diamond import all_clock_edges  # noqa: E402
from interlaced import constraints, equality_slack, indirect_cycle  # noqa: E402
from cards import replay  # noqa: E402
from flat import run as flat_witness  # noqa: E402


def load_archive(name):
    return json.loads(gzip.decompress((TRIALS / "data" / name).read_bytes()))


def detections():
    isolated = load_archive("isolated-trials.json.gz")
    reserves = load_archive("reserve-trials.json.gz")
    assert isolated["root"] == reserves["root"]
    sink = reserves["sink"]
    case = reserves["cases"]["15"]
    isolated_trial = next(t for t in isolated["trials"] if t["grant"] == 15)
    solo = tickets.solo_flight(isolated_trial, sink)
    trigger = next(i for i, (e, v, _) in enumerate(solo) if (e[0], v) == (19, 8))
    release = max(i for i in range(trigger + 1) if solo[i][0][0] == 0)
    tickets.checked_prefix(case["prefix"], solo[: trigger + 1], isolated_trial)
    prefix = solo[release : trigger + 1]
    tracks = {}
    for mode, donors in (("withheld", [8]), ("funded", [8, 19]), ("mixed", [8, 8])):
        route = list(prefix)
        source = dict(local=case["arms"][mode], grants=donors)
        if mode == "mixed":
            ledger, _ = tickets.books(source, sink)
            assert ledger[8][0]["before"] == 2
        else:
            trace = tickets.follow(source, sink, 8)
            tail, recovered = tickets.suffix_route(trace)
            assert recovered and recovered["site"] == 0
            route += tail
        track = []
        for leg, (issue, v, r) in enumerate(route, 1):
            assert r is not None and v == r[0]
            track.append(
                dict(
                    leg=leg,
                    station=v,
                    entry=r[1],
                    credit=r[2],
                    issuer=issue[0],
                    side=issue[3],
                    ordinal=issue[4],
                )
            )
        tracks[mode] = track
    assert all(
        len({(x["issuer"], x["side"], x["ordinal"]) for x in t}) == len(t)
        for t in tracks.values()
    )
    return tracks


def returns(track):
    visits = defaultdict(list)
    for e in track:
        visits[e["station"]].append(e)
    intervals = []
    for site, rows in visits.items():
        for first, second in zip(rows, rows[1:]):
            assert (
                first["entry"] < second["entry"] and first["credit"] < second["credit"]
            )
            intervals.append(
                (first["leg"], second["leg"], site, second["credit"] - first["credit"])
            )
    return sorted(intervals, key=lambda z: (z[1], z[0], z[2]))


def pack(intervals):
    """Disjoint open intervals; each right-minus-half cuts its entire overlap class."""
    pieces = []
    for window in intervals:
        if not pieces or window[0] >= pieces[-1][1]:
            pieces.append(window)
    cuts = [i[1] - 0.5 for i in pieces]
    for left, right, _, _ in intervals:
        assert any(left < c < right for c in cuts)
    return pieces


def heaviest(intervals):
    ends = [w[1] for w in intervals]
    totals = [0]
    parent = []
    for i, (start, _, _, weight) in enumerate(intervals):
        prev = bisect_right(ends, start, hi=i)
        include = weight + totals[prev]
        selected = include > totals[-1]
        totals.append(include if selected else totals[-1])
        parent.append((prev if selected else i, selected))
    schedule = []
    i = len(intervals)
    while i:
        j, selected = parent[i - 1]
        if selected:
            schedule.append(intervals[i - 1])
        i = j
    assert sum(w[3] for w in schedule) == totals[-1]
    return list(reversed(schedule))


def check_longest_path(track, windows):
    """Independent time-line potential, an upper certificate for every packed sum."""
    result = {}
    for criterion, index in (("count", None), ("unitTicks", 3)):
        potential = [0] * (len(track) + 1)
        ends = defaultdict(list)
        for w in windows:
            ends[w[1]].append(w)
        for right in range(1, len(potential)):
            potential[right] = max(
                [potential[right - 1]]
                + [
                    potential[w[0]] + (1 if index is None else w[index])
                    for w in ends[right]
                ]
            )
        assert all(
            potential[b] - potential[a] >= (1 if index is None else wt)
            for a, b, _, wt in windows
        )
        result[criterion] = potential[-1]
    return result


def score(track):
    wins = returns(track)
    packing, heavy = pack(wins), heaviest(wins)
    best = check_longest_path(track, wins)
    assert best == {"count": len(packing), "unitTicks": sum(w[3] for w in heavy)}
    # Validate certificates on all pairs, not just consecutive sightings.
    seen = defaultdict(list)
    for e in track:
        seen[e["station"]].append(e)
    all_pairs = 0
    for rows in seen.values():
        for i, x in enumerate(rows):
            for y in rows[i + 1 :]:
                all_pairs += 1
                assert any(x["leg"] < w[1] - 0.5 < y["leg"] for w in packing)
    assert all(a[1] <= b[0] for a, b in zip(heavy, heavy[1:]))
    by_site = Counter()
    for _, _, s, delta in heavy:
        by_site[s] += delta
    return dict(
        identifiedReceipts=len(track),
        stations=len(seen),
        allSameStationPairs=all_pairs,
        consecutiveRevisits=len(wins),
        minInterruptions=len(packing),
        equalTickLowerBound=best["unitTicks"],
        countWitness=[list(w) for w in packing],
        tickWitness=[list(w) for w in heavy],
        tickCoefficients={str(s): c for s, c in sorted(by_site.items())},
        firstExample=[track[packing[0][0] - 1], track[packing[0][1] - 1]],
    )


def compare(a, b, schedule):
    assert len(a) <= len(b)
    assert all(
        (x["station"], x["issuer"], x["side"], x["ordinal"])
        == (y["station"], y["issuer"], y["side"], y["ordinal"])
        for x, y in zip(a, b)
    )
    held = 0
    changes = []
    for first, last, site, prior in schedule:
        target = b[last - 1]["credit"] - b[first - 1]["credit"]
        assert site == b[last - 1]["station"] == b[first - 1]["station"]
        held += target
        if prior != target:
            changes.append([first, last, site, prior, target])
    return dict(total=held, changes=changes)


def run():
    t = detections()
    reports = {k: score(track) for k, track in t.items()}
    fixed = compare(t["withheld"], t["funded"], reports["withheld"]["tickWitness"])
    compare(t["mixed"], t["withheld"], reports["mixed"]["tickWitness"])
    differences = []
    for old, new in zip(returns(t["withheld"]), returns(t["funded"]), strict=True):
        assert old[:3] == new[:3]
        if new[3] != old[3]:
            differences.append(
                dict(
                    legs=list(old[:2]),
                    site=old[2],
                    before=old[3],
                    after=new[3],
                    localRecords={
                        mode: [t[mode][old[0] - 1], t[mode][old[1] - 1]]
                        for mode in ("withheld", "funded")
                    },
                )
            )
    interlaced = {}
    for m, track in t.items():
        edges = constraints(track)
        slack = equality_slack(track, edges, returns(track))
        assert slack["maxDirectTwoProduct"] == "1" and slack["selected"]
        interlaced[m] = dict(
            directedComparisons=len(edges),
            nestedEnclosures=sum(map(len, edges.values())),
            equalCycleWithExtra=slack,
            triangle=indirect_cycle(edges, track),
        )
    # Replay the withheld choice on the separately funded history, and the mixed
    # prefix's choice on both intact histories, using actual endpoint tickets.
    full = interlaced["withheld"]["equalCycleWithExtra"]["selected"]
    before = interlaced["mixed"]["equalCycleWithExtra"]["selected"]
    for who, witness in (
        ("funded", full),
        ("funded", before),
        ("withheld", before),
        ("mixed", before),
    ):
        records = witness["extra"] + [
            ev for row in witness["enclosures"] for ev in row["events"]
        ]
        assert all(t[who][ev["leg"] - 1] == ev for ev in records)
    raw = load_archive("reserve-trials.json.gz")
    diamond = all_clock_edges(t, raw["cases"]["15"], raw["sink"], geometry)
    dataFiles = ["reserve-trials.json.gz", "isolated-trials.json.gz"]
    return dict(
        sha256={
            f: sha256((TRIALS / "data" / f).read_bytes()).hexdigest() for f in dataFiles
        },
        arms=reports,
        heldUnchangedSchedule=fixed,
        changedReturnClocks=differences,
        interlaced=interlaced,
        completeClockDiamond=diamond,
    )


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument(
        "--record", action="store_true", help="Write measured certificate and replay"
    )
    if not __debug__:
        cmd.error("Use assertions for verification")
    args = cmd.parse_args()
    value = run()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(
            json.dumps(value, ensure_ascii=False, separators=(",", ":")) + "\n"
        )
    else:
        assert json.loads(path.read_bytes()) == value
    flat = flat_witness()
    fit_file = HERE / "flat.json"
    if args.record:
        fit_file.write_text(json.dumps(flat, indent=2) + "\n")
    else:
        assert flat == json.loads(fit_file.read_text())
    cards = replay(value, flat)
    card_path = HERE / "replay.json"
    if args.record:
        card_path.write_text(json.dumps(cards, ensure_ascii=False, indent=2) + "\n")
    else:
        assert json.loads(card_path.read_bytes()) == cards
    for name, arm in value["arms"].items():
        print(
            name,
            {
                k: arm[k]
                for k in (
                    "identifiedReceipts",
                    "allSameStationPairs",
                    "consecutiveRevisits",
                    "minInterruptions",
                    "equalTickLowerBound",
                    "firstExample",
                )
            },
        )
    print(
        "Held clock sum",
        value["heldUnchangedSchedule"],
        "changes",
        len(value["changedReturnClocks"]),
    )

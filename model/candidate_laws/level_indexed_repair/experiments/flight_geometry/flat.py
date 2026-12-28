"""Explicit 3+1 Minkowski station curves joining the measured grant-15 endpoints."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
from math import sqrt
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
TRIALS = CANDIDATE / "observer_trials"
sys.path[:0] = [str(TRIALS), str(HERE)]
import geometry  # noqa: E402
from full_flat import full  # noqa: E402

DATA = TRIALS / "data"


def load(name):
    raw = (DATA / name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def radial_direction(home):
    k = home + 1
    return F(1 - k * k, 1 + k * k), F(2 * k, 1 + k * k)


def chord_squared(coords, start, end, scale, den):
    u0, v0 = coords[start]
    u1, v1 = coords[end]
    return F(scale, den) ** 2 * (u1 - u0) * (v1 - v0)


def station_curves(points, tracker, scale, den):
    addresses = {}
    curves = {}
    halves = []
    proper_lengths = []
    complete = 0
    count = 0
    for site, track in tracker.items():
        direction = radial_direction(site)
        assert sum(v * v for v in direction) == 1 and direction not in addresses
        addresses[direction] = site
        marks = geometry.clock_marks(track)
        received = [mark for mark, e in zip(marks, track) if e[-1] == 1]
        assert all(b - a == 1 for a, b in pairwise(received))
        complete += max(0, len(received) - 1)
        local = {}
        for (x, y), (m, n) in zip(pairwise(track), pairwise(marks)):
            u0, v0 = points[x]
            u1, v1 = points[y]
            assert u1 > u0 and v1 > v0
            chord = chord_squared(points, x, y, scale, den)
            duration = n - m
            q2 = (chord - duration**2) / 4
            # q^2 is the exact squared transverse offset at mean chart t,x.
            assert q2 > 0 and chord / 4 - q2 == duration**2 / 4
            assert duration > 0
            local[x, y] = (duration, q2)
            halves.append(q2)
            proper_lengths.append(duration)
            count += 1
        curves[site] = local
    return curves, dict(
        stations=len(tracker),
        clockPieces=count,
        straightTimelikeHalves=2 * count,
        completeReceiptIntervals=complete,
        minHalfHeightSquared=str(min(halves)),
        maxHalfHeightSquared=str(max(halves)),
        smallestLocalProperPiece=str(min(proper_lengths)),
    )


def representative(points, core, scale, den, tracker, owners, sets):
    out = {}
    for places in sets:
        events = [core[2 * n - 1] for n in places]
        home = owners[events[0]]
        assert owners[events[1]] == home
        local = tracker[home]
        marks = geometry.clock_marks(local)
        proper = marks[local.index(events[1])] - marks[local.index(events[0])]
        assert proper == 1
        chord = chord_squared(points, *events, scale, den)
        assert chord > 0
        length = sqrt(chord)
        out["-".join(map(str, places))] = dict(
            legs=places,
            events=[list(e) for e in events],
            chordSquared=str(chord),
            chordApprox=round(length, 10),
            station=home,
            properTicks=int(proper),
            deficitApprox=round(length - 1, 10),
        )
    return out


def single(books, sink, core, ends, chart, scale):
    order, past, _ = geometry.interval(books, sink, *ends)
    strict, den = geometry.strict_coordinates(core, order, past)
    assert den == chart["denominator"] and scale == chart["chartScale"]
    tracks = geometry.station_tracks(books, strict)
    allowed = geometry.adjacent_axes(strict)
    original = {e[:3] for e in core}
    extras = set(allowed) - original
    output = {}
    for name, ties in (("timelikeTransfers", extras), ("nullTransfers", set(allowed))):
        points, axes = geometry.tie_at_receipt(strict, ties, allowed)
        assert len(set(map(tuple, points.values()))) == len(order)
        check = geometry.check_minkowski(points, order, past, axes, tracks)
        if name == "timelikeTransfers":
            assert all(
                [list(e), *points[e]] == [row[0], *row[-2:]]
                for e, row in zip(order, chart["events"], strict=True)
            )
        curves, clocks = station_curves(points, tracks, scale, den)
        owners = {e: i for i, track in tracks.items() for e in track}
        booked = []
        airborne = F(0)
        for i in range(0, len(core), 2):
            x, y = core[i : i + 2]
            assert (
                x[:3] == y[:3] and x[-1] == 0 and y[-1] == 1 and owners[x] != owners[y]
            )
            length2 = chord_squared(points, x, y, scale, den)
            carrier = 0 if name == "nullTransfers" else scale
            assert length2 == carrier**2
            airborne += carrier
            if i + 2 < len(core):
                z = core[i + 2]
                assert owners[y] == owners[z] and (y, z) in curves[owners[y]]
                booked.append(curves[owners[y]][y, z][0])
        examples = representative(
            points,
            core,
            scale,
            den,
            tracks,
            owners,
            [
                [2006, 2018],
                [2010, 2016],
                [2016, 2024],
                [2018, 2020],
                [2021, 2023],
                [566, 584],
                [577, 583],
                [569, 571],
                [583, 587],
                [584, 586],
            ],
        )
        assert all(
            examples[k]["chordSquared"] == str((47 * 2 * (b - a)) ** 2)
            for k in examples
            for a, b in [examples[k]["legs"]]
        )
        a, b = ends
        launchspan = chord_squared(points, a, b, scale, den)
        count = len(past)
        output[name] = dict(
            events=count,
            orderedPairs=sum(p.bit_count() for p in past),
            incomparablePairs=count * (count - 1) // 2
            - sum(p.bit_count() for p in past),
            **check,
            **{k: v for k, v in clocks.items() if k != "stations"},
            originalTransfers=len(original),
            custodySegments=len(booked),
            custodyProperTime=str(sum(booked)),
            continuousBodyProperTime=str(sum(booked) + airborne),
            launchReturnChordSquared=str(launchspan),
            localDeficits=examples,
        )
    return output


def run():
    reserve = load("reserve-trials.json.gz")
    case = reserve["cases"]["15"]
    books = {
        mode: geometry.concatenate(case["prefix"], case["arms"][mode])
        for mode in ("withheld", "funded")
    }
    metric = load("metric.json")
    bounds = tuple(map(tuple, metric["bounds"]))
    core, _, height = geometry.interval(books["withheld"], reserve["sink"], *bounds)
    assert height == len(core) == 4052 and all(
        e[-1] == i % 2 for i, e in enumerate(core)
    )
    charts = load("chart-events.json.gz")
    out = {
        m: single(b, reserve["sink"], core, bounds, charts[m], metric["commonScale"])
        for m, b in books.items()
    }
    all_books = {
        **books,
        "mixed": geometry.concatenate(case["prefix"], case["arms"]["mixed"]),
    }
    whole = {
        m: full(m, b, reserve["sink"], geometry, station_curves)
        for m, b in all_books.items()
    }
    files = ["chart-events.json.gz", "reserve-trials.json.gz", "metric.json"]
    return dict(
        sha256={f: sha256((DATA / f).read_bytes()).hexdigest() for f in files},
        scale=metric["commonScale"],
        arms=out,
        wholeAcquisitions=whole,
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--record", action="store_true")
    if not __debug__:
        arg.error("Use assertions")
    args = arg.parse_args()
    report = run()
    path = HERE / "flat.json"
    if args.record:
        path.write_text(json.dumps(report, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == report
    for name, a in report["arms"].items():
        row = a["timelikeTransfers"]
        print(
            name,
            row["events"],
            row["incomparablePairs"],
            row["completeReceiptIntervals"],
            row["localDeficits"]["2006-2018"],
            row["localDeficits"]["2016-2024"],
        )

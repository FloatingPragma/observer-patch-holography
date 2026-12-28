"""Rebuild the enrolled native clock-group records and test independent local kinematic readers."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
GROUP = HERE / "clock-group.json"
sys.path[:0] = [
    str(HERE),
    str(LAW / "experiments/flight_geometry"),
    str(LAW / "observer_trials"),
]
from check import detections  # noqa: E402
from sky_replay import replay  # noqa: E402
import flat  # noqa: E402
import geometry  # noqa: E402
from sky import (  # noqa: E402
    controls,
    inner,
    D,
    sqrt,
    near,
    observe,
    regular_sky,
    show,
    solve_colours,
    solve_sky,
)


def mpq(q):
    return D(q.numerator) / q.denominator


def native_group():
    study = json.loads(GROUP.read_text())
    group = study["closedGroups"]
    assert all(
        sha256((LAW / "observer_trials" / "data" / f).read_bytes()).hexdigest()
        == digest
        for f, digest in study["sourceDigests"].items()
    )
    t = detections()
    submitted = {e["leg"]: e for e in group["receipts"]}
    assert all(t[mode][n - 1] == e for n, e in submitted.items() for mode in t)
    homes = {r["station"] for r in group["rows"]}
    used = set()

    def tick(left, right, s):
        a, b = submitted[left], submitted[right]
        assert s == a["station"] == b["station"] and b["credit"] == a["credit"] + 1
        used.update((left, right))

    for row in group["rows"]:
        a, b = row["outer"]
        tick(a, b, row["station"])
        assert len(row["inner"]) == 4
        end = a
        for left, right, s in row["inner"]:
            assert a < left < right < b and end <= left and s in homes
            tick(left, right, s)
            end = right
    assert set(submitted) == used and len(homes) == 12
    return t, group


def half_velocities(points, track, site, scale, den, start, end):
    a = track.index(start)
    b = track.index(end)
    marks = geometry.clock_marks(track)
    assert marks[b] - marks[a] == 1
    dy, dz = map(mpq, flat.radial_direction(site))
    pieces = []
    for i in range(a, b):
        dur = marks[i + 1] - marks[i]
        u, v = points[track[i]]
        w, z = points[track[i + 1]]
        t = F(scale * (w - u + z - v), 2 * den)
        x = F(scale * (z - v - w + u), 2 * den)
        radicand = t * t - x * x - dur * dur
        assert radicand > 0
        transverse = sqrt(mpq(radicand)) / mpq(dur)
        for sign in (1, -1):
            U = [
                mpq(t / dur),
                mpq(x / dur),
                sign * transverse * dy,
                sign * transverse * dz,
            ]
            assert near(inner(U, U), 1)
            pieces.append((dur / 2, U))
    assert sum(w for w, _ in pieces) == 1
    chord2 = flat.chord_squared(points, start, end, scale, den)
    return pieces, chord2


def test_interval(points, local, row, by_leg, scale, den):
    site = row["station"]
    legs = row["outer"]
    receipts = [by_leg[n] for n in legs]
    keys = [(e["issuer"], e["side"], e["ordinal"], 1) for e in receipts]
    pieces, chord2 = half_velocities(points, local[site], site, scale, den, *keys)
    beams = regular_sky()
    skies = [observe(v, beams) for _, v in pieces]
    mean = D(0)
    most = None
    for i, ((wi, u), (G, a)) in enumerate(zip(pieces, skies)):
        for j, ((wj, v), (H, b)) in enumerate(zip(pieces, skies)):
            truth = inner(u, v)
            angular = solve_sky(G, H)
            colour = solve_colours(G, [q / p for q, p in zip(b, a)])
            assert angular is not None and near(angular, truth) and near(colour, truth)
            mean += mpq(wi * wj) * angular
            sample = (angular, i, j)
            if most is None or angular > most[0]:
                most = sample
    assert near(mean, mpq(chord2)) and most[0] + D("1e-25") >= (4 * mpq(chord2) - 1) / 3
    output = dict(
        station=site,
        outerReceipts=receipts,
        modeledHalves=len(pieces),
        orderedOpticalPairs=len(pieces) ** 2,
        chordRatioSquared=str(chord2),
        meanGammaFromAngles=show(mean),
        largestGammaFromAngles=show(most[0]),
        largestPairIndices=list(most[1:]),
    )
    if site == 34:
        chosen = skies[-2:]
        output["exampleLocalSkies"] = [
            dict(
                angularFactors=[
                    format(g[i, j], ".65g") for i, j in combinations(range(4), 2)
                ],
                relativeColours=[format(x, ".65g") for x in colors],
            )
            for g, colors in chosen
        ]
        output["exampleLastTurnGamma"] = show(solve_sky(chosen[0][0], chosen[1][0]))
    return output


def full_models(group):
    reserve = flat.load("reserve-trials.json.gz")
    metric = flat.load("metric.json")
    raw = reserve["cases"]["15"]
    bounds = tuple(map(tuple, metric["bounds"]))
    sink = reserve["sink"]
    books = {
        m: geometry.concatenate(raw["prefix"], raw["arms"][m])
        for m in ("withheld", "funded")
    }
    core, _, height = geometry.interval(books["withheld"], sink, *bounds)
    assert height == 4052
    orig = {e[:3] for e in core}
    archived = flat.load("chart-events.json.gz")
    by_leg = {e["leg"]: e for e in group["receipts"]}
    result = {}
    for arm, b in books.items():
        order, past, _ = geometry.interval(b, sink, *bounds)
        strict, den = geometry.strict_coordinates(core, order, past)
        loc = geometry.station_tracks(b, strict)
        allowed = geometry.adjacent_axes(strict)
        for name, ties in (
            ("timelikeTransfers", set(allowed) - orig),
            ("nullTransfers", set(allowed)),
        ):
            coords, axes = geometry.tie_at_receipt(strict, ties, allowed)
            if name == "timelikeTransfers":
                assert all(
                    tuple(r[-2:]) == tuple(coords[tuple(r[0])])
                    for r in archived[arm]["events"]
                )
            rows = [
                test_interval(coords, loc, row, by_leg, metric["commonScale"], den)
                for row in group["rows"]
            ]
            result[f"{arm}/{name}"] = rows
    return result


def limiting_cases():
    # Four unit velocities have equal time component 4, norm +1 and
    # pairwise spatial dot product -15/3. Opposite directions give -15.
    k = 4
    square = k * k - 1
    tetra = k * k + F(square, 3)
    line = k * k + square
    assert tetra == 21 and F(4 + 12 * tetra, 16) == k * k
    assert line == 31 and F(2 + 2 * line, 4) == k * k
    p = F(1, 1024)
    fast = 1 + F(k - 1, p)
    assert (1 - p) + p * fast == k
    # On a flat spatial cylinder these endpoints can have distinct lifts.
    # Over one wrap a constant four-velocity (4, sqrt(15)) has duration 1.
    cylinder_time = 4
    circumference_squared = 15
    cylinder_time_squared = cylinder_time**2
    winding_duration_squared = cylinder_time_squared - circumference_squared
    assert winding_duration_squared == 1
    return dict(
        cylinderControl=dict(
            circumferenceSquared=circumference_squared,
            staticDuration=cylinder_time,
            windingDurationSquared=winding_duration_squared,
            constantFrameRelativeGamma=1,
        ),
        localDimension=3,
        endpointRatio=k,
        minimumMeanRelativeGamma=k * k,
        minimumEssentialSupRelativeGamma=str(tetra),
        minimumRelativeKineticOverRest=str(tetra - 1),
        relativeSpeedOverCLower=show(sqrt(1 - D(1) / mpq(tetra**2))),
        alignedDopplerFactorLower=show(D(21) + sqrt(440)),
        sameEndpointAndDurationOppositePairGamma=str(line),
        rareChangedFraction=str(p),
        rareOppositePairGamma=str(2 * fast * fast - 1),
        twoUniformSamplesBothQuiet=str((1 - p) ** 2),
    )


def run():
    tracks, group = native_group()
    return dict(
        clockCertificateSHA256=sha256(GROUP.read_bytes()).hexdigest(),
        nativeTracks={k: len(v) for k, v in tracks.items()},
        stations=[r["station"] for r in group["rows"]],
        matchedNativeReceipts=len(group["receipts"]),
        fourTicksPerOuter=4,
        limits=limiting_cases(),
        opticalControls=controls(),
        hypotheticalLocalOpticsOnFlatModels=full_models(group),
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--record", action="store_true")
    if not __debug__:
        arg.error("Use assertions")
    args = arg.parse_args()
    result = run()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())
    view = replay(result)
    view_path = HERE / "replay.json"
    if args.record:
        view_path.write_text(json.dumps(view, indent=2, ensure_ascii=False) + "\n")
    else:
        assert view == json.loads(view_path.read_text())
    print(
        result["matchedNativeReceipts"],
        "native endpoints; gamma floor",
        result["limits"]["minimumEssentialSupRelativeGamma"],
        "controls",
        result["opticalControls"],
    )

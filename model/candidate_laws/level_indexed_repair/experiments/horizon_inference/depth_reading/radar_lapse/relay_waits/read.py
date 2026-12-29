"""Read marked relay waits, horizon bounds and the clock-scale ambiguity from the native records."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from math import pi, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
compatible = run_path(str(HERE / "compatible.py"))["check"]
radar = run_path(str(HERE.parent / "read_radar.py"))


def source_routes(books):
    """Find the ticket that first carried a tag to each visited home."""
    issued = {}
    arrived = {}
    for home, events in books.items():
        for event in events:
            _, _, incoming, _, peer, ordinal, mask = event
            if incoming:
                for bit in (2, 4, 8, 16):
                    if mask & bit:
                        arrived.setdefault((home, bit), event)
            else:
                issued[home, peer, ordinal] = event

    def path(origin, target, bit):
        legs = []
        seen = set()
        while target != origin:
            assert target not in seen
            seen.add(target)
            receive = arrived.get((target, bit))
            if receive is None:
                assert not legs
                return []
            source = receive[4]
            send = issued[source, target, receive[5]]
            assert send[-1] == receive[-1] and send[-1] & bit
            if legs:
                assert receive[0] < legs[-1][3]
            legs.append(
                [
                    source,
                    target,
                    send[3],
                    send[0],
                    send[1],
                    receive[3],
                    receive[0],
                    receive[1],
                    receive[5],
                    receive[6],
                ]
            )
            target = source
        return legs[::-1]

    return path


def inspect(row, earlier):
    caller = row["caller"]["station"]
    beacon = row["responder"]["station"]
    assert caller == 0 and row["caller"]["degree"] == row["responder"]["degree"] == 3
    for key in ("caller", "responder"):
        assert row["relayBooks"][str(row[key]["station"])] == row[key]
        assert row[key]["station"] == earlier[key]["station"]
        for field in ("near", "priority", "degree"):
            assert row[key][field] == earlier[key][field]
        assert [w & 7 for w in bytes.fromhex(row[key]["words"])] == [
            w & 7 for w in bytes.fromhex(earlier[key]["words"])
        ]
    books = {int(h): radar["read"](raw) for h, raw in row["relayBooks"].items()}
    path = source_routes(books)
    routes = {}
    for bit in (2, 4, 8, 16):
        origin, target = (caller, beacon) if bit < 8 else (beacon, caller)
        routes[bit] = path(origin, target, bit)
        assert routes[bit] == row["chains"][str(bit)]
        if bit in (2, 8):
            # Other markers present on the same ticket can change.
            assert [hop[:-1] for hop in routes[bit]] == [
                hop[:-1] for hop in earlier["chains"][str(bit)]
            ]
    assert (
        not routes[16] if (row["level"], row["mount"]) == (5, "corner") else routes[16]
    )

    # Convert local intervals only under the stated equal-spacing hypothesis.
    sent = routes[4][0][4] - routes[2][0][4]
    assert sent == 96 and (routes[2][0][4], routes[4][0][4]) == (9, 105)
    homes = {v for chain in (routes[2], routes[8]) for hop in chain for v in hop[:2]}
    periods = {}
    for home in sorted(homes - {caller}):
        first = path(caller, home, 2)
        second = path(caller, home, 4)
        assert [hop[:3] for hop in first] == [hop[:3] for hop in second]
        periods[home] = second[-1][7] - first[-1][7]
        assert periods[home] > 1
    assert periods[beacon] == sent
    T = routes[8][-1][7] - routes[2][0][4]
    b = routes[8][0][4] - routes[2][-1][7]
    waits = []
    for bit in (2, 8):
        for into, out in zip(routes[bit], routes[bit][1:]):
            home, wait = into[1], out[4] - into[7]
            assert out[0] == home and out[3] > into[6] and wait >= 0
            waits.append((home, wait))
    nominal = sum(Q(sent * wait, periods[h]) for h, wait in waits)
    lower = sum(Q((sent - 1) * max(0, wait - 1), periods[h] + 1) for h, wait in waits)
    responder_minimum = Q((sent - 1) * max(0, b - 1), periods[beacon] + 1)
    remaining_upper = T + 1 - responder_minimum - lower
    assert remaining_upper >= 0
    # Even allowing a distinct proper duration for every observer's credit,
    # the beacon's measured pulse spacing bounds its duration in caller units.
    direct_lower = T - 1 - Q((sent + 1) * (b + 1), periods[beacon] - 1)

    # Equal unknown proper duration per credit, direct static radial light.
    lapse_minimum = Q(periods[beacon] - 1, sent + 1)
    caller_cross = routes[8][-1][7] - routes[4][0][4]
    beacon_cross = routes[4][-1][7] - routes[8][0][4]
    crossed = beacon_cross - 1
    crossed_lower = (
        caller_cross - 1 + (crossed if crossed >= 0 else crossed / lapse_minimum)
    )
    D = max(0, crossed_lower, T - 1 - Q(b + 1) / lapse_minimum)
    s2 = Q(D**2) / (8 * (1 / lapse_minimum - 1))
    screen_radius = sqrt(20 * 4 ** row["level"] * float(radar["PIXEL_AREA"]) / (4 * pi))

    # Explicit family of fits to the endpoint timing stamps if each observer
    # has an independent positive proper duration per credit.
    outward = Q(T - b, 2)
    origin = Q(routes[2][0][4]) + outward - routes[2][-1][7]
    for bit, chain in routes.items():
        if not chain:
            continue
        start, end = chain[0][4], chain[-1][7]
        in_caller_units = end + origin - start if bit < 8 else end - start - origin
        assert in_caller_units == outward > 0

    return dict(
        level=row["level"],
        mount=row["mount"],
        condition=row["condition"],
        beacon=beacon,
        callerPeriod=sent,
        beaconPeriod=periods[beacon],
        firstEcho=T,
        responderWait=b,
        relayVisits=len(waits),
        visitsWithAtLeastTwoWaitingCredits=sum(w >= 2 for _, w in waits),
        relayPeriods=dict(sorted(periods.items())),
        relayWaitsOnOutwardThenReturn=waits,
        relayWaitAtNominalDates=str(nominal),
        transferAtNominalDates=str(T - b - nominal),
        relayWaitLowerWithClockWindows=str(lower),
        transferUpperWithClockWindows=str(remaining_upper),
        directEndpointLowerWithIndependentRates=str(direct_lower),
        separatedIntervalsWithIndependentRates=direct_lower > remaining_upper,
        secondAnswerRecorded=bool(routes[16]),
        directTransitLower=D,
        directLapseLower=str(lapse_minimum),
        radiusInCallerCreditUnitsSquaredLower=str(s2),
        radiusInCallerCreditUnitsLower=round(sqrt(s2), 6),
        uniformProperTimePerCreditUpperInPlanckTimes=round(screen_radius / sqrt(s2), 7)
        if s2
        else None,
        positiveDatingWitness=compatible(books, routes),
        nominalOneWayTimeFromEndpointsOnly=str(outward),
        responderClockOriginInCallerCredits=str(origin),
    )


def main():
    long = radar["load_archive"](HERE / "long-period.json.gz")
    near = radar["load_archive"](HERE.parent / "near.json.gz")
    corner = radar["load_archive"](HERE.parents[1] / "tickets.json.gz")
    controls = {
        (r["level"], mount, r["condition"]): r
        for mount, rows in (("near", near), ("corner", corner))
        for r in rows
    }
    results = []
    for row in long:
        key = (row["level"], row["mount"], row["condition"])
        measured = inspect(row, controls[key])
        if measured["condition"] == "wait":
            prompt = next(
                s
                for s in results
                if (s["level"], s["mount"], s["condition"]) == (*key[:2], "prompt")
            )
            assert (
                measured["firstEcho"] - prompt["firstEcho"]
                == measured["responderWait"] - prompt["responderWait"]
                == 3
            )
            assert (
                measured["relayWaitsOnOutwardThenReturn"]
                == prompt["relayWaitsOnOutwardThenReturn"]
            )
            assert measured["relayPeriods"] == prompt["relayPeriods"]
        results.append(measured)
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    results = main()
    data = json.dumps(results, indent=2) + "\n"
    archive = HERE / "readings.json"
    if args.record:
        archive.write_text(data)
    assert data == archive.read_text()
    for s in results:
        print(
            s["level"],
            s["mount"],
            s["condition"],
            s["relayWaitAtNominalDates"],
            s["relayWaitLowerWithClockWindows"],
            s["transferUpperWithClockWindows"],
            s["directTransitLower"],
            s["radiusInCallerCreditUnitsLower"],
            s["uniformProperTimePerCreditUpperInPlanckTimes"],
        )

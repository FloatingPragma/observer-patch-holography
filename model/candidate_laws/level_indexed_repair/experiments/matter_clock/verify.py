"""Rebuild the two-clock comparison directly from the public endpoint books."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
TRIALS = HERE.parent.parent / "observer_trials"
sys.path.insert(0, str(TRIALS))
from tickets import checked_prefix, solo_flight

DIGESTS = {
    "isolated-trials.json.gz": "5e882e3a6e94d561e2bb4e451e7f9a629a2901751766cbe4f728f0e2864c2258",
    "reserve-trials.json.gz": "fcc4ac8f709052ba7922d7c8988f3850e675265890759c4c974af0ce57df53dc",
}
A, B = 17, 28


def archive(name):
    data = (TRIALS / "data" / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == DIGESTS[name]
    return json.loads(gzip.decompress(data))


def stamp(route, index, start=0):
    issue, peer, receipt = route[index]
    assert receipt and peer == receipt[0] and issue[4] == receipt[4]
    return dict(
        leg=index - start + 1,
        payer=issue[0], side=issue[3], ordinal=issue[4],
        payerEntry=issue[1], payerCredit=issue[2],
        receiver=peer, incomingSlot=receipt[3],
        receiverEntry=receipt[1], receiverCredit=receipt[2],
    )


def visits(route, start, end):
    return [stamp(route, i, start) for i in range(start, end) if route[i][1] in (A, B)]


def station_sequence(events):
    return "".join("A" if e["receiver"] == A else "B" for e in events)


def census(route, lo, end, sites):
    """Count reciprocal neighbouring nests with a one-tick outer interval."""
    payees = [v for _, v, _ in route[lo:end]]
    last, nesting = {}, set()
    for j, v in enumerate(payees):
        if v in last:
            inner = Counter(payees[last[v] + 1:j])
            for b in sites[str(v)]["near"]:
                if inner[b] >= 2:
                    nesting.add((v, b))
        last[v] = j
    return sorted((u, v) for u, v in nesting if u < v and (v, u) in nesting)


def read():
    isolated = archive("isolated-trials.json.gz")
    reserves = archive("reserve-trials.json.gz")
    assert (isolated["root"], isolated["sink"]) == (reserves["root"], reserves["sink"])
    enroll = {}
    all_patterns = {}
    for trial in isolated["trials"]:
        number = trial["grant"]
        route = solo_flight(trial, isolated["sink"])
        all_patterns[number] = station_sequence(visits(route, 0, len(route)))
        if number not in (12, 15, 32):
            continue
        if number == 12:
            control = visits(route, 0, len(route))
            continue
        first = next(i for i, (s, v, _) in enumerate(route) if (s[0], v) == (19, 8))
        lo = max(i for i in range(first + 1) if route[i][0][0] == 0)
        checked_prefix(reserves["cases"][str(number)]["prefix"], route[:first + 1], trial)
        window_end = first + 1 if number == 15 else len(route)
        both = visits(route, lo, window_end)
        assert station_sequence(both).startswith("ABBAAB")
        six = both[:6]
        for who in (A, B):
            credits = [row["receiverCredit"] for row in six if row["receiver"] == who]
            assert credits == list(range(credits[0], credits[0] + 3))
        enroll[number] = dict(events=six, startCredit=route[lo][0][2],
                              triggerLeg=first - lo + 1, soloTransfers=len(route))
        if number == 15:
            neighbors = census(route, lo, first + 1, trial["sites"])
            assert neighbors[0] == (A, B) and len(neighbors) == 45
            assert all(row["leg"] < first - lo + 1 for row in six)
            assert six[3]["payer"] == B and six[5]["payer"] == A
            # Register 72's own receipts within A1 to B1, before the reserve.
            thirds = [
                stamp(route, i, lo)
                for i in range(lo + six[0]["leg"], lo + six[1]["leg"] - 1)
                if route[i][1] == 72
            ]
            assert [r["receiverCredit"] for r in thirds] == [1740, 1741, 1742]
            assert all(six[0]["leg"] < s["leg"] < six[1]["leg"] for s in thirds)
    assert station_sequence(control) == "BBABA"
    assert set(all_patterns) == set(range(1, 33))
    for who in (A, B):
        credits = [e["receiverCredit"] for e in control if e["receiver"] == who]
        assert credits == list(range(credits[0], credits[0] + len(credits)))

    # A permissive test: two affine clocks fit grant 12, with coordinates
    # twice the local credit plus a station-dependent offset.
    base = {u: next(e["receiverCredit"] for e in control if e["receiver"] == u)
            for u in (A, B)}
    fit = [2 * (e["receiverCredit"] - base[e["receiver"]]) + (3 if e["receiver"] == A else 0)
           for e in control]
    assert fit == [0, 2, 3, 4, 5]

    # The own-clock differences below use only an order embedding as a
    # test of the algebra. The legs have no elapsed-time or phase units.
    a1, b1, b2, a2, a3, b3 = [v["leg"] for v in enroll[15]["events"]]
    residual = (a2-a1) - (a3-a2) + (b3-b2) - (b2-b1)
    assert residual == (b1-a1) + 2*(a2-b2) + (b3-a3) == 42
    assert residual >= thirds[-1]["leg"] - thirds[0]["leg"]

    return dict(archives=DIGESTS, settlement=isolated["root"], pair=[A, B],
                reciprocalNeighborPairs=len(neighbors), grant15=enroll[15],
                thirdObserver=thirds, grant32Isolated=enroll[32],
                admissibleGrant12=dict(events=control, monotoneAffineValues=fit),
                isolatedPatterns={str(n): s for n, s in all_patterns.items() if s})


def replay(result):
    rows = result["grant15"]["events"]

    def frame(label, row, reading, values=()):
        return dict(label=label,
                    substrate=f'{row["payer"]} paid door {row["side"]}, ticket {row["ordinal"]}, to {row["receiver"]}.',
                    observer=f'Observer {row["receiver"]}',
                    clock=f'Receipt {row["receiverCredit"]}, local entry {row["receiverEntry"]}',
                    reading=reading,
                    values=[dict(label="Matched flight leg", value=str(row["leg"])),
                            *[dict(label=k, value=v) for k, v in values]])

    third = result["thirdObserver"]
    frames = [
        frame("First receipt at 17", rows[0], "One released unit is being tracked by matching each payment to its neighbour’s receipt."),
        frame("An independent clock advances", third[2],
              "Station 72 receives the same unit three times before its first receipt at 28.",
              [("72’s three receipt counts", ", ".join(str(s["receiverCredit"]) for s in third))]),
        frame("First receipt at 28", rows[1], "The visit to 72 lies between the first readings at 17 and 28."),
        frame("Second receipt at 28", rows[2], "One whole increment at 28 fits inside the first increment at 17."),
        frame("Forecast from four receipts", rows[3], "If each credit always adds a fixed amount of a common strictly advancing phase, 28 must see its third visit before 17 sees its third."),
        frame("Third receipt at 17", rows[4], "17 receives the original again. Its neighbour is still waiting for its third receipt."),
        frame("Third receipt at 28", rows[5], "17 pays the original directly to 28. The third visits arrived in the opposite order to the fixed-rate forecast.",
              [("Expected first", "28"), ("Observed first", "17")]),
    ]
    return dict(id="matter-clock", title="Two clocks on one released probe",
                rows=["OW-02", "OW-03", "OW-30"],
                preparation="Bounded Level 202 patch, seed 1499, grant 15 at observer 0. These transfers precede the separate reserve at flight leg 1,976.",
                scope="A control for reading a carried material phase from two raw receipt clocks. Physical phase, rest energy and matter dispersion remain open.",
                frames=frames)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the two evidence files")
    args = parser.parse_args()
    results = read()
    for name, data in [("readings.json", results), ("replay.json", replay(results))]:
        payload = json.dumps(data, indent=2, ensure_ascii=False) + "\n"
        path = HERE / name
        if args.write:
            path.write_text(payload, encoding="utf-8")
        else:
            assert path.read_text(encoding="utf-8") == payload, name
    print("45 neighbouring pairs; grant 15 and isolated grant 32 reverse the affine forecast; grant 12 admits it.")


if __name__ == "__main__":
    main()

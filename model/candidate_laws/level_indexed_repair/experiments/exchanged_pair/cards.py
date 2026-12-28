"""Render the two endpoint books side by side in the Collider player."""

import argparse
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(census, trials, reports, arms, clocks):
    main, repeat = trials
    left, right = main["routes"]
    pair = main["grants"]
    assert pair == [0, 8]
    frames = [
        frame(
            "Two neighbours’ books are enough to check each payment",
            "Settle the complete Level 0 sphere. When service clears, admit one new unit at station 0 and one at station 8.",
            "Stations 0 and 8",
            "Each station starts from its own settled book.",
            "Follow the issue at one end and the receipt at the other. Advance each track by one payment per frame. The paired step numbers carry no elapsed-time information.",
            [
                ("Source 0 · opening credit", main["both"]["local"]["0"]["credit"]),
                ("Source 8 · opening credit", main["both"]["local"]["8"]["credit"]),
            ],
        )
    ]
    for n, (a, b) in enumerate(zip(left, right), 1):
        values = []
        for source, hop in zip(pair, (a, b)):
            values.append(
                (
                    f"From {source} · {hop['issuer']} → {hop['station']}",
                    f"side {hop['door']} · ticket {hop['ordinal']} · issue entry {hop['debit']} · receipt entry {hop['entry']}",
                )
            )
        frames.append(
            frame(
                f"Payment {n} on each route",
                f"{a['issuer']} pays {a['station']}. On the other route {b['issuer']} pays {b['station']}.",
                f"Receiving stations {a['station']} and {b['station']}",
                f"{a['station']} reads credit {a['credit']} · {b['station']} reads credit {b['credit']}",
                "Each payer had one eligible unit. Both payees recorded its ticket and payload."
                if n < len(left)
                else "Station 8 now holds the original from 0. Station 0 holds the original from 8. Both receipts are present at the same native pause.",
                values,
            )
        )
    assert all(
        c["endpointTicketMatches"]
        and c["endpointPrefixes"][0] == c["endpointPrefixes"][1]
        for c in main["singleControls"]
    )
    frames.append(
        frame(
            "Each receiver can see the same return when funded alone",
            "Rerun twice, withholding one grant at a time. At the funded home the received unit can only be its own.",
            "Station 0 on its own trial and station 8 on its own trial",
            "0 reads credit 101 at entry 205 · 8 reads credit 93 at entry 189",
            "Each receiver’s compact book through its selected receipt matches its two-grant book byte for byte. Pooling the intervening payments distinguishes the origins.",
            [
                ("At 0 · both preparations", "5 → 0 · side 0 · ticket 34"),
                ("At 8 · both preparations", "7 → 8 · side 0 · ticket 32"),
            ],
        )
    )
    received = reports["readings"]["8"]["receiptOfForwardedReportAt25"]
    assert received["joint"]["ticket"] == received["single"]["ticket"] == [8, 1, 32]
    frames.append(
        frame(
            "A second observer reads what the compact book omits",
            "Station 8 receives the clock marks of 0 and 11 from 5 and forwards them to station 25.",
            "Stations 8 and 25",
            "8 reads credit 91 at entry 185 · 25 reads credit 75 at entry 152",
            "The carried marks distinguish both grants from 8 funded alone. Station 25 confirms the difference on exactly the same ticket. Tracing which source supplied a specific unit still requires the funding records.",
            [
                (label, str(received[arm]["carried"]))
                for label, arm in [
                    ("Two grants · marks at 25", "joint"),
                    ("8 alone · marks at 25", "single"),
                ]
            ],
        )
    )
    direct = next(
        row["targetWitness"]
        for row in arms["arms"]
        if row["targetWitness"] and row["targetWitness"]["kind"] == "direct"
    )
    endings = [direct["endpointPayments"][str(u)][-1] for u in pair]
    lengths = [len(direct["backwardsRoutes"][str(u)]) for u in pair]
    assert lengths == [20, 12] and not direct["ordinaryPause"]
    frames.append(
        frame(
            "Keep both sources and bring each original home",
            "Release at 0. After 8 forwards the arriving original on its entry 185, let 8 release its own unit.",
            "Receiving stations 0 and 8",
            "0 reads credit 101 · 8 reads credit 93",
            "Each receiver sees the same final ticket, word and delivered clock marks as in the exchange. Tracing these 32 payments in their joint causal past gives two direct returns. The direct receipt stops occurred at different service pauses.",
            [
                (
                    f"At {u} · {length} payments from home",
                    f"ticket {r['ticket']} · entry {r['entry']} · reported clocks {r['carried']}",
                )
                for u, length, r in zip(pair, lengths, endings)
            ],
        )
    )
    last = clocks["distinctClockAtJointCut"]
    assert len(last) == 7 and set(last).isdisjoint(
        clocks["firstDifferences"]["compact"]
    )
    frames.append(
        frame(
            "Nine stations can distinguish the routes",
            "Compare the actual holdings and payment records through the matched receipt stops, including the installed clock reports from stations 0 and 11.",
            "Station 4 and eight other witnesses",
            "4 reads credit 96 at entry 195",
            "Stations 5 and 8 retain different payment orders. Seven others retain different clock reports. If these are sharp quantum records, a readout at this cut that omits even one witness gives the same result for either phase sign.",
            [
                (
                    "4’s stored marks · exchange",
                    str(last["4"]["exchanged"]["retained"]),
                ),
                ("4’s stored marks · direct", str(last["4"]["direct"]["retained"])),
                (
                    "Other clock-report witnesses",
                    ", ".join(k for k in last if k != "4"),
                ),
            ],
        )
    )
    conflict = census[0]["cases"]["conflict"]["exchange"]["conflict"]
    assert conflict["forcedLater"]["entry"] == 204
    frames.append(
        frame(
            "Two genuine visits can fail the joint test",
            "On the same settled sphere, grant at 4 and 17. Both originals reach the opposite source.",
            "Stations 4 and 17",
            "4 selects entry 197 · 17 selects entry 189",
            "The receipt at 17 already depends on entry 204 at 4. A causal history ending with both selected local stops is impossible.",
            [
                ("Earlier proposed stop at 4", "credit 97"),
                ("Required later entry at 4", "credit 100"),
            ],
        )
    )
    last = [path[-1] for path in repeat["routes"]]
    frames.append(
        frame(
            "Repeat on a second independently settled sphere",
            "Repeat every source pair with seed 1901. The first native exchange there starts at 6 and 16.",
            "Stations 16 and 6",
            " · ".join(f"{p['station']} reads credit {p['credit']}" for p in last),
            "Both originals reach the opposite source after twenty payments apiece. A spin or statistics measurement still needs a receiver sensitive to the relative phase of exchanged and direct histories.",
            [
                (
                    "Preparations in the two censuses",
                    sum(r["counts"]["trials"] for r in census),
                ),
                (
                    "Compatible exchanged prefixes",
                    sum(r["counts"]["exchangeJoint"] for r in census),
                ),
                (
                    "Exchange at an ordinary native pause",
                    sum(r["counts"]["nativeExchange"] for r in census),
                ),
            ],
        )
    )
    return dict(
        id="exchanged-pair",
        title="Did the two released units exchange places?",
        rows=["OW-04", "OW-07"],
        preparation="Two separately funded homes on a fully settled Level 0 sphere. All 703 source pairs on each of two openings.",
        scope="Matched receipts certify which original reaches each source. A three-dimensional exchange description fits the displayed paths. Both exchange signs fit. A direct history gives the same endpoint tickets and nine stations retain distinguishing records.",
        frames=frames,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads((HERE / "results.json").read_text())
    with gzip.open(HERE / "witnesses.json.gz", "rt") as src:
        trials = json.load(src)
    reports = json.loads((HERE / "reports.json").read_text())
    content = (
        json.dumps(
            replay(
                data,
                trials,
                reports,
                json.loads((HERE / "direct.json").read_text()),
                json.loads((HERE / "clock-witnesses.json").read_text()),
            ),
            ensure_ascii=False,
            indent=2,
        )
        + "\n"
    )
    path = HERE / "replay.json"
    if args.write:
        path.write_text(content)
    else:
        assert path.read_text() == content
    print(f"Verified {len(json.loads(content)['frames'])} frames")

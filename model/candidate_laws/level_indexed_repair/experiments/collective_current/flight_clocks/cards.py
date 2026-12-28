"""Build the replay from held route predictions, local clock comparisons and the reporter."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from predict import closing_counts, digest


def card(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def stamp(pair):
    return f"entry {pair[0]}, credit {pair[1]}"


def deck():
    checked = json.loads(gzip.decompress((HERE / "results.json.gz").read_bytes()))
    frozen = json.loads(gzip.decompress((HERE / "held-forecast.json.gz").read_bytes()))
    reporter = json.loads((HERE / "reporter.json").read_bytes())
    load = json.loads((HERE / "load/readings.json").read_bytes())
    assert [len(t) for t in load["calibration"]] == [0, 1, 2]
    selected = {
        t["gate"]: t["cuts"] for t in load["readings"] if t["background"] == "L"
    }
    service = selected["v241"]
    assert [t["entry"] for t in service] == [232, 233, 234, 235]
    paid = [[len(t["paid"][k]) for t in service] for k in range(2)]
    assert paid == [[1, 0, 1, 0], [2, 1, 2, 1]]
    assert [len(t["paid"][0]) for t in selected["cleared"]] == [1, 0]
    matched = service[2]["paid"][0][0]
    assert matched["ticket"] == [7, 0, 40] and matched["payee"] == 8
    assert frozen["seed"] == 2713 and frozen["base"] == [0, 1, 8]
    closed = closing_counts(frozen["opening"], frozen["reference"])[3]
    path = frozen["paths"]["0"]
    held = next(t for t in checked["comparisons"]["heldLevel0"] if t["donor"] == 0)
    assert held["seed"] == frozen["seed"] and held["issuesSHA256"] == digest(path)
    wait = next(d for d in held["delays"] if d["site"] == 3)
    assert path[:2] == [[0, 0, 37, 215, 105], [3, 1, 36, 209, 103]]
    assert (
        path[0][:3] == wait["arrival"] and path[1] == wait["departure"] + wait["issue"]
    )
    assert closed["next"] == 1 and closed["sent"][1] == 35 and closed["near"][1] == 12
    patch = next(
        r
        for r in checked["comparisons"]["bounded202"]
        if r["reference"] == "original-shut" and r["joint"] == "reference-shut"
    )
    repeat = next(d for d in patch["delays"] if d["site"] == 49)
    assert repeat["arrival"] == [72, 2, 582] and repeat["departure"] == [49, 0, 606]
    local = {t["background"]: t for t in reporter["trials"] if t["gate"] == "v240"}
    assert (
        set(local) == {"L", "R"}
        and reporter["seed"] == 1901
        and reporter["reporter"] == 7
    )
    for name, t in local.items():
        lights = next(c for c in t["controls"] if c["mode"] == "positive")
        idx = next(
            i
            for i, e in enumerate(t["terminals"])
            if e["site"] == t["excessExit"]["site"]
            and e["ordinal"] == t["excessExit"]["ordinal"]
        )
        ticks = int(name == "L")
        assert t["sourceCut"]["version"] == 240 and t["ticks"] == ticks
        assert sum(t["arrival"]["missingBySlot"]) == ticks
        assert lights["departure"] == lights["terminalLamps"][idx] == [ticks, ticks]
        assert t["excessExit"]["credit"] == 67
    g = checked["groups"]
    counts = [g[k]["issues"] for k in ("archivedLevel0", "heldLevel0", "bounded202")]
    waits = sum(v["arrivalsEarlierByCredit"] for v in g.values())
    early = sum(v["arrivalsEarlierByEntry"] for v in g.values())
    assert (counts, waits, early) == ([698, 3000, 4944], 158, 166)
    frames = [
        card(
            "Forecast the departure at observer 3",
            "On a fresh settled sphere, clear the three background grants. Before any joint exposure, follow the next doors for an extra grant at 0.",
            "Observers 0 and 3 · held seed 2713",
            f"3’s cleared reference: {stamp([closed['credit'] + closed['debit'], closed['credit']])}",
            "The first additional payment from 0 reaches 3. Its next departure should use door 1, ordinal 36, when its own credit reads 103.",
            [
                ("First ticket from 0", "Door 0 · ordinal 37"),
                ("Predicted recipient of 3’s payment", closed["near"][1]),
                ("Predicted departure at 3", stamp(path[1][3:])),
            ],
        ),
        card(
            "Receive the same ticket during the background",
            "In one fork, admit the extra unit with the three background grants. In the other, release it after all three have cleared.",
            "Observer 3 · first extra intake",
            f"Joint: {stamp(wait['jointArrival'])} · after clearance: {stamp(wait['serialArrival'])}",
            "In both runs 3 receives the payment issued by 0 through door 0, ordinal 37. With the background active, the payment arrives one receipt credit earlier at 3.",
            [
                ("Joint arrival credit", wait["jointArrival"][1]),
                ("After-clearance arrival credit", wait["serialArrival"][1]),
            ],
        ),
        card(
            "Send the excess on to observer 12",
            "Observer 3 records an ordinary intake before forwarding the excess in the joint exposure. In the after-clearance control its excess intake is immediately followed by its debit.",
            "Observer 3 · outgoing door 1, ordinal 36",
            f"Both departures: {stamp(wait['issue'])}",
            "Both issuance stamps match the frozen forecast. The intervening wait at the same station is one receipt in the joint run and zero in the control.",
            [
                (
                    "Joint wait in 3’s receipts",
                    wait["issue"][1] - wait["jointArrival"][1],
                ),
                ("After-clearance wait", wait["issue"][1] - wait["serialArrival"][1]),
                ("Departures in donor 0’s held flight", held["issues"]),
            ],
        ),
        card(
            "Check a measured wait on the Level 202 flight",
            "The original unit is at 49. Admit a further grant at 72 and use the separately measured original-only flight to identify the additional paid tickets.",
            "Observer 49 · bounded Level 202, seed 1499",
            f"Joint receipt: {stamp(repeat['jointArrival'])} · departure: {stamp(repeat['issue'])}",
            "49 receives 72’s ticket and waits one of its own receipt credits before issuing its forecast departure. The bounded trial uses the previously enrolled ticket route.",
            [
                ("Incoming at 49", "From 72 · door 2 · ordinal 582"),
                ("Outgoing at 49", "Door 0 · ordinal 606"),
                ("Departures in this comparison", patch["issues"]),
            ],
        ),
        card(
            "Read observer 7’s forecast at the collector",
            "On seed 1901, admit the extra unit when 8’s own book reaches entry 240. A calibrated observer 7 marks its expected wait and then its measured wait on two reserved report bits.",
            "Observer 7 and collectors 36 and 32",
            f"7’s intake → debit credits: L {local['L']['arrival']['credit']} → {local['L']['departure']['credit']} · R {local['R']['arrival']['credit']} → {local['R']['departure']['credit']}",
            "In background L one ordinary receipt is still due. In R none is due. The terminal payment in each trial carries the two corresponding readings.",
            [
                ("36 in L at own credit 67", "1 forecast · 1 observed"),
                ("32 in R at own credit 67", "0 forecast · 0 observed"),
            ],
        ),
        card(
            "Test what observer 7 can pay during the wait",
            "On a separate copy at each local entry, stop incoming transfers and let 7 pay ordinary tickets. Repeat with one calibration unit added.",
            "Observer 7 and receiving observer 8 · seed 1901, L",
            f"7’s entries 232–235; 8 matches the return at {stamp([matched['payeeEntry'], matched['payeeCredit']])}",
            "At entry 233 the excess is at 7, yet 7 can make zero fresh payments. An ordinary arrival at 234 restores one payment, ticket (7, 0, 40) to 8. This detector measures available transfers.",
            [
                ("Payments without preload", " → ".join(map(str, paid[0]))),
                ("With one extra unit", " → ".join(map(str, paid[1]))),
                ("After-clearance control, entries 234–235", "1 → 0"),
                ("Prepared calibration counts", "0, 1, 2"),
            ],
        ),
        card(
            "Compare all registered departures",
            "Count each additional issue once, including the terminal issue. Each forecast uses its issuer’s reference clearance and visits by the single excess.",
            "Issuing and receiving observers on three sets of flights",
            f"{sum(v['comparisons'] for v in g.values())} paired exposures · each station’s own notebook",
            "All 8,642 departures have the predicted local credit and entry. An arrival can move earlier. Measuring a material phase, frequency, wavelength or rest energy requires an independent instrument.",
            [
                ("Archived whole-sphere departures", counts[0]),
                ("Held whole-sphere departures", counts[1]),
                ("Bounded Level 202 departures", counts[2]),
                ("Earlier arrivals by credit / entry", f"{waits} / {early}"),
            ],
        ),
    ]
    brackets = json.loads((HERE / "bracketed_ticks/results.json").read_bytes())
    selected = [
        r
        for r in brackets["bounded202"]["trains"]
        if r["setting"]["joint"] == "reference-51" and r["events"][0][0] == 51
    ]
    assert len(selected) == 2
    for r in selected:
        assert [e[:3] for e in r["events"]] == [
            [51, 2, 582],
            [51, 2, 583],
            [51, 2, 584],
        ]
        assert r["clock0"]["possibilities"] == [[0, 3]]
    issue, receipt = sorted(selected, key=lambda r: r["events"][0][3])
    issuer_ticks = [s[2] for s in issue["siteStamps"]]
    receiver_ticks = [s[2] for s in receipt["siteStamps"]]
    assert issuer_ticks == [1740, 1743, 1746] and receiver_ticks == [1744, 1747, 1750]
    ada = brackets["bounded202"]["bestNamed"]
    ada_ticks = [t["stamp"][2] for t in ada["ticks"]]
    assert ada["clock"] == 0 and ada_ticks == [1954, 1955, 1956]
    full = json.loads((HERE / "bracketed_ticks/native.json").read_bytes())
    dark = full["bounded"]
    assert dark["owner"] == 0 and dark["final"][0] == dark["final"][1]
    assert dark["final"][0]["finalJournalLength"] == 3931
    assert dark["receivedDark"] == dark["receivedJoint"]
    assert all(
        len(t["pages"]) == 10 and len(t["marks"]) == 2 for t in dark["receivedJoint"]
    )
    flights = [
        r
        for group in brackets.values()
        for r in group["trains"]
        if r["events"][0][3] == 0
    ]
    returning = next(
        r
        for r in flights
        if r["setting"].get("donor") == 19 and r["events"][0][0] == 19
    )
    bea = next(b for b in returning["best"] if b["clock"] == 11)
    assert bea["possibilities"] == [[3, 0]]
    home11 = next(t for t in full["whole"] if t["donor"] == 19 and t["owner"] == 11)
    assert home11["expandedBooksMatch"] and home11["receivedPagesAndMarksMatch"]
    assert home11["lastTestedCredit"] == 100
    funding = json.loads((HERE / "bracketed_ticks/witness.json").read_bytes())
    for name, allowed, counts in [
        ("patch", [49], [0, 3]),
        ("whole", [0, 1, 19], [3, 0]),
    ]:
        for comparison in funding[name]["readings"].values():
            assert comparison["possibleMatchedTickCounts"] == [counts]
            ticks = [t for c in comparison["causalCertificates"] for t in c["ticks"]]
            assert len(ticks) == 3 and all(
                t["possibleGrantSites"] == allowed for t in ticks
            )
    quiet = next(r for r in flights if r["setting"].get("donor") == 12)
    assert quiet["qualifyingClocks"] == 0
    separated = sum(bool(r["disjoint"]) for r in flights)
    assert (separated, len(flights)) == (8, 9)
    frames.extend(
        [
            card(
                "Compare three departures with observer 0’s independent receipts",
                "On the bounded Level 202 flight, 51 pays 72 three times through door 2. Match ordinary intakes at outside observer 0 with the reference that withholds the extra grant.",
                "Observer 0 (Ada), issuer 51 and receiver 72",
                f"51’s receipt credits {' → '.join(map(str, issuer_ticks))} · 72’s {' → '.join(map(str, receiver_ticks))}",
                "51 counts three credits in each gap. Between both the issues and the matched arrivals, Ada counts zero and then three. The original unit at 49 must fund all three of her tickets, even with an extra grant at 51.",
                [
                    ("Issue ordinals", "582 → 583 → 584"),
                    ("Ada’s intervening credits", ", ".join(map(str, ada_ticks))),
                    ("Counts on Ada’s clock", "0 then 3"),
                    ("Ada’s matching journal at clearance", "3,931 entries"),
                ],
            ),
            card(
                "Try the same clock comparison on the held sphere",
                "On held seed 2713, donor 19 pays 10 three times. Count ordinary receipts at observer 11 whose local paid history through the receipt matches the reference.",
                "Observer 11 (Bea) and issuer 19 · donor 12 as control",
                "19’s credits 93 → 96 → 99 · in the control, 12’s credits 95 → 98 → 101",
                "Bea’s receipts through credit 100 match the reference, including the signals they carry. Three fall in the first gap and zero in the second. Donor 19 could fund them. In the donor-12 control neither gap forces a matching outside tick.",
                [
                    ("Bea’s matching ticks, donor 19", "3 then 0"),
                    (
                        "Trains distinguished by some outside clock",
                        f"{separated} of {len(flights)}",
                    ),
                    ("Donor 12’s receiving station", "23"),
                ],
            ),
        ]
    )
    return dict(
        id="flight-clocks",
        title="Can a station forecast when the moving excess leaves?",
        rows=["OW-02", "OW-03", "OW-30"],
        preparation="Compare one extra grant during a finite background with a separate cleared reference. The excess is identified by outgoing door ordinals and matched receipts.",
        scope="Predicts local notebook credits and entries of the moving excess under fixed background grants, cyclic doors and full clearance. The clock measures its station’s receipts. A calibrated phase or energy of the excitation remains open.",
        frames=frames,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    text = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(text)
    assert text == path.read_text()
    print("Nine flight-clock cards match the checked local readings.")

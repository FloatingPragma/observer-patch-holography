"""Build and verify the source-displacement cards directly from the outlet books."""

import argparse
import gzip
from fractions import Fraction
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import score

sys.path.insert(0, str(HERE / "calibration"))
from analyze import report
from clock_readers.check import report as clock_measurements


def card(label, substrate, observer, clock, reading, pairs):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=name, value=str(value)) for name, value in pairs],
    )


def reading(c, k):
    return [c["backgrounds"][b][k] for b in ("L", "R")]


def stamps(events):
    return " · ".join(
        f"{e['site']} credit {e['credit']}, entry {e['entry']}" for e in events
    )


def checked_readings(
    folder, reader, entry, filename="readings.json", *, sort_keys=False
):
    source = HERE / "two_turns" / folder
    verified = runpy.run_path(str(source / reader))[entry]()
    raw = (source / filename).read_text()
    assert json.dumps(verified, indent=2, sort_keys=sort_keys) + "\n" == raw
    return json.loads(raw)


def two_turn_cards():
    measured = checked_readings(".", "read.py", "check")
    assert measured["workOutcomes"] == [[1, 0], [0, 1]]
    assert measured["readingsAtEachTurnPair"] == [0, 1, 2]
    return [
        card(
            "Follow three sources through the same two switches",
            "On a separate prepared Level 202 apparatus, set both forks before release. Follow the successive payments from each source through the first fork, a reunion and the second fork.",
            "Witnesses 33363981 and 33363989 count the tasks their neighbours paid for",
            "Each witness counts its receipts up to its own closing payment.",
            "The first switch sends the unit through 33358338 or 33358348. The second selects which witness records one task. All three sources match the directly funded standard. Both witnesses read zero on a blank.",
            [
                ("Matched legs per source flight", measured["paidLegsPerFlight"]),
                ("Unmarked flights", measured["unmarkedDonorFlights"]),
                (
                    "Additional flights with a source mark",
                    measured["donorFlights"] - measured["unmarkedDonorFlights"],
                ),
                ("Tasks before closure, by switch", "(1, 0) or (0, 1)"),
            ],
        ),
        card(
            "Change the surrounding reading at fixed turns",
            "Repeat each paid flight with both collector totals fixed. Change which bystanders pay the collectors. After the task windows close, probe the surrounding registers.",
            f"{measured['inventoryReporters']} reporters and the same two task witnesses",
            "Each reporter records its first fresh issue. The witnesses retain the receipts from before their closing payments.",
            "At every switch pair the pooled probe readings can give zero, plus one or minus one modulo three. The same source still takes the same two turns and pays the same task when the bystanders change.",
            [
                ("Pooled readings at each pair of turns", "0, +1, −1"),
                (
                    "Switch, bystander and priority settings",
                    measured["calibratedSettings"],
                ),
                (
                    "Exposures including direct and blank controls",
                    measured["exposures"],
                ),
            ],
        ),
    ]


def side_contact_card():
    measured = checked_readings("side_contact", "read.py", "run")
    recovery = checked_readings("recovery", "price.py", "run")
    assert recovery["task"] == [33364068, 33363979]
    assert recovery["fixedCaptureTestGrants"] == 3
    assert [(r["inputs"], r["extraMeterGrants"]) for r in recovery["prices"]] == [
        (0, 2),
        (1, 1),
        (2, 0),
    ]
    work = measured["work"]
    assert work["openLeft"]["science"] == work["openLeft"]["pilot"] == [1, 0]
    assert work["openLeft"]["both"] == [1, 1]
    assert work["openLeft"]["mixedDifference"] == [-1, 1]
    assert all(
        work[arm]["mixedDifference"] == [0, 0]
        for arm in ("divertedLeft", "divertedRight", "openRight")
    )
    return card(
        "Admit a second payment through a side contact",
        "Fund a pilot at 33363969 alongside the science release. Aim its third payment at the left task or divert it to 33360900. Repeat with the second fork facing either task.",
        "Left witness 33363981 and right witness 33363989",
        "Each witness counts receipts up to its own closing payment. The common recovery meter measures the cost of one payment from 33364068 to 33363979.",
        "With the contact open and the fork facing left, either input alone pays one left task. Together they pay one left and one right. Diverting the pilot or turning the fork right removes this extra response. All three science sources behave alike.",
        [
            ("Science alone / pilot alone, left and right tasks", "(1, 0) / (1, 0)"),
            ("Both present / both absent", "(1, 1) / (0, 0)"),
            ("Both minus each alone plus the blank", "−1 left, +1 right"),
            (
                "Extra grants at that meter for 0 / 1 / 2 inputs, after 3 fixed catch grants",
                "2 / 1 / 0",
            ),
        ],
    )


def source_probe_card():
    record = checked_readings("source_contact", "check.py", "audit")
    rows = {
        e["source"]: e
        for e in record["example"]
        if e["contact"] and not e["second"] and e["source"] is not None
    }
    for donor, row in rows.items():
        through_inlet = donor == 33358336
        assert row["sourceOfSidePayment"] == ("probe" if through_inlet else "pilot")
        assert row["inlet"]["issue"] == ([2, 1] if through_inlet else [1, 0])
        assert row["side"]["receipt"] == [3, 2]
        assert row["summedWork"] == row["omittedProbeWork"] == [1, 1]
    assert set(rows) == {32670748, 32676866, 33358336}
    tagged = record["markedProbe"]
    assert tagged["exposures"] == tagged["receivedZero"] + tagged["receivedOne"] == 256
    assert (tagged["receivedOne"], tagged["receivedZero"]) == (64, 192)
    assert all(
        row["bit"] == int(row["source"] == 33358336) for row in tagged["examples"]
    )
    return card(
        "Probe a launch site after the flight clears",
        "After each unmarked science flight, probe 33358336. Then fund inlet 33363969 directly. In a separate repeat, put the same bit on the probe in every arm.",
        "Inlet 33363969 and left task 33363992, with the contact open and fork facing left",
        "The inlet issues on credit 1 after a launch from 33358336, or credit 0 after either other launch. The task receives the side payment on credit 2 for all three.",
        "Only a previous launch at the probed site directs the probe and its bit to the side receiver. After either other launch the later pilot supplies the same side payment unmarked. The three donors give identical task counts, including when the probe is omitted.",
        [
            ("Final tasks, left and right", "(1, 1)"),
            ("Bit 1 after launch at the probed site", f"{tagged['receivedOne']} of 64"),
            (
                "Bit 0 after either other launch or a blank",
                f"{tagged['receivedZero']} of 192",
            ),
            (
                "Equal-funding reverse-order controls",
                record["checks"]["reverseOrderControls"],
            ),
        ],
    )


def occupied_catches_card():
    result = checked_readings(
        "recovery/resolution", "check.py", "echoes", "echoes.json", sort_keys=True
    )
    direct = {tuple(e["catches"]): e for e in result["examples"] if e["trial"] is None}
    pair = direct[33363981, 33363989]
    triple = direct[33360900, 33363981, 33363989]
    assert pair["count"] == 2 and triple["count"] == 3
    assert pair["close"] == triple["close"] == ["in", 33363979, 3]
    left = pair["localBook"]
    right = triple["localBook"]
    assert len(left) == len(right) == 7
    assert [event[:2] for event in left] == [event[:2] for event in right]
    assert (left[3], right[3]) == (["in", 33364071, 2], ["in", 33364071, 0])
    assert (
        [r for r in result["held"] if r["captured"] != r["read"]]
        == result["failures"]
        == []
    )
    return card(
        "Count a third capture at the same work price",
        "Compare two occupied catches with three. Set one outgoing bit at the common meter in every trial and challenge all three catches. A different bit on a payment from 33363979 closes the count.",
        "Meter 33364068 counts incoming payments that carry no copy of its outgoing bit",
        "With two or three occupied catches the meter sees the same payers and payees. Its fourth entry, on credit 3, is a payment from 33364071. The closing receipt arrives on credit 5.",
        "That fourth entry carries the meter’s bit in the pair control and arrives unmarked in the triple. Counting the unmarked receipts resolves all three captures although both preparations already pay the first work task without a top-up.",
        [
            (
                "Unmarked receipts, pair / triple",
                f"{pair['count']} / {triple['count']}",
            ),
            ("Blank, before its closing payment", direct[()]["count"]),
            (
                "Held trials correct, including three captures",
                f"{sum(r['exposures'] for r in result['held'])} of 456",
            ),
            (
                "Trials with all three captures",
                next(r["exposures"] for r in result["held"] if r["captured"] == 3),
            ),
        ],
    )


def moving_price_card():
    record = checked_readings("recovery/moving_price", "check.py", "verify")
    example = record["examples"][0]
    transfer = example["atTransfers"][1]
    payer, door, ordinal = transfer["ticket"]
    receiver = transfer["payee"]
    assert (payer, receiver, door, ordinal) == (33358346, 33358363, 0, 1)
    prices = example["prices"][str(payer)]
    costs = [
        dict(prices[cut])[receiver] for cut in ("upstream", "arrival", "forwarded")
    ]
    assert costs == [1, 0, 3]
    next_task = example["prices"][str(receiver)]["arrival"][0]
    assert next_task == [33358366, 0]
    third = [example[key][-1] for key in ("freeBlank", "freeDirect", "freeFlight")]
    assert third == [[33360914, 3], [33360914, 2], [33360914, 3]]
    return card(
        "Follow the price of a payment across one handoff",
        "Release an unmarked unit from 32670748. On matched copies before intake, after intake and after forwarding, add grants at the tested payer until the same neighbour receives a payment.",
        f"Station {payer} pays {receiver}. Then {receiver} can pay {next_task[0]} without another grant.",
        f"{payer} issues at entry {transfer['issue'][0]}, credit {transfer['issue'][1]}. {receiver} records the same ticket at entry {transfer['intake'][0]}, credit {transfer['intake'][1]}.",
        "The first payer needs one fewer grant at intake. After it forwards the unit, its doors have rotated and the free next payment is available at the receiving station. At the catcher, allowing further traffic makes the third task cheaper after a direct deposit than after the 21-payment flight.",
        [
            (
                f"Grants to reach {receiver}, before / at / after passage",
                " / ".join(map(str, costs)),
            ),
            (
                "Third task at catcher, blank / direct deposit / flight",
                " / ".join(str(n) for _, n in third),
            ),
            ("Flights compared", record["flights"]),
            (
                "Named door prices checked on matched copies",
                record["isolatedDoorPrices"],
            ),
        ],
    )


def deck():
    d = score()
    primary, control = d["cohorts"]
    missing = reading(primary, "missing")
    added = reading(primary, "added")
    cm, ca = reading(control, "missing"), reading(control, "added")
    frames = [
        card(
            "Move one background grant",
            "Observer 8 receives one grant in each reference. Withhold it on a fresh copy of each opening.",
            "All six outlet stations",
            stamps(missing),
            "One ticket goes missing. Relocating a background grant from 0 to 1 changes which outlet loses it.",
            [
                ("Missing outlet, L", missing[0]["site"]),
                ("Missing outlet, R", missing[1]["site"]),
                ("Frozen outlet-score shift", "+2"),
            ],
        ),
        card(
            "Double the grant in L",
            "From the original L opening admit two grants at 8, alongside two at 0 and one at 1. Read all five terminal payments.",
            f"Outlet {added[0]['site']}",
            stamps(added[:1]),
            "The new ticket is at the positive outlet, as the equal-and-opposite prediction required for this background.",
            [
                ("Predicted outlet", d["primaryPredictedAdded"][0]),
                ("Observed outlet", added[0]["site"]),
                ("Door / ordinal", f"{added[0]['side']} / {added[0]['ordinal']}"),
            ],
        ),
        card(
            "Hold the prediction fixed in R",
            "Give one background grant to 0 and two to 1. Again admit the second unit at 8 and compare every collector with its own reference.",
            f"Outlet {added[1]['site']} and the five other collectors",
            stamps(added[1:]),
            "The extra ticket lands on a zero-score outlet. The response turns the other way, but falls short of the predicted magnitude.",
            [
                ("Predicted outlet", d["primaryPredictedAdded"][1]),
                ("Observed outlet", added[1]["site"]),
                ("Predicted score shift", "−2"),
                ("Observed score shift", primary["observedScoreShifts"]["added"]),
            ],
        ),
        card(
            "Try the independent opening",
            "Repeat all six doses and the same outlet scores on whole Level 0 seed 1879.",
            "All six outlet stations",
            stamps([cm[0], *ca]),
            "In this transfer control the missing outlet stays fixed, while the additional outlet changes. Counting establishes which station paid the extra ticket.",
            [
                ("Missing outlets", f"{cm[0]['site']} → {cm[1]['site']}"),
                ("Added outlets", f"{ca[0]['site']} → {ca[1]['site']}"),
                ("Missing score shift", control["observedScoreShifts"]["missing"]),
                ("Added score shift", control["observedScoreShifts"]["added"]),
            ],
        ),
    ]
    all_donors = report()
    witness = next(
        r["endpoints"]
        for r in all_donors["rows"]
        if r["seed"] == 1879 and r["donor"] == 0
    )
    special = [0, 0, 0, 1, 0, 0]
    checked = [f for f in all_donors["heldForecasts"] if f["scores"] == special]
    frames.append(
        card(
            "Test the surviving calibration",
            "Across all 38 donors on the first opening, only outlet 35 could have a different score. Test that meter on the held opening.",
            "Outlets 32 and 35, held donor 0",
            stamps([witness["pL"], witness["pR"]]),
            "The meter correctly predicted that donor 0’s added ticket would move into 35. Six other donors contradicted the frozen forecasts.",
            [
                (
                    "Held added outlets",
                    f"{witness['pL']['site']} → {witness['pR']['site']}",
                ),
                (
                    "Held forecasts that passed",
                    f"{sum(f['passes'] for f in checked)}/{len(checked)}",
                ),
                ("Donors in each opening", 38),
            ],
        )
    )
    witness = next(
        r["endpoints"]
        for r in all_donors["rows"]
        if r["seed"] == 1879 and r["donor"] == 36
    )
    assert witness["mL"] == witness["mR"]
    frames.append(
        card(
            "Read the comparison that joins all six outlets",
            "With donor 36 the same ticket is missing in both backgrounds. The added ticket moves from 35 to 34.",
            "Outlets 36, 35 and 34",
            stamps([witness["mL"], witness["pL"], witness["pR"]]),
            "A zero shift of the missing ticket requires 35 and 34 to score equally. Four earlier comparisons now force all six scores equal, even with a separate positive gain for every donor.",
            [
                (
                    "Equalities connecting the outlets",
                    len(all_donors["combined"]["minimumForest"]),
                ),
                ("Rank among six scores", all_donors["combined"]["rank"]),
                ("Remaining measurable displacement", "Zero"),
            ],
        )
    )
    clock_data = clock_measurements()
    gates = clock_data["gates"]
    case = gates["37"]["tickets"]
    frames.append(
        card(
            "Read the terminal clock as well as the outlet",
            "Use the same missing and added tickets from all 308 exposures. Give observer 37 one beep at its own terminal credits 65 or 66.",
            "Observer 37 and the five other outlet stations",
            stamps([case["mL"], case["pR"]]),
            "The equal opposite shifts can be heard for donor 37. Another clock gate works for donor 34. Every other donor gives zero for any common score of the outlet, entry, receipt credit and ordinal that balances every comparison.",
            [
                ("Donor 37, missing / added", "−1 / +1"),
                ("Donor 34, separate clock gate", "+1 / −1"),
                (
                    "Possible nonzero settings",
                    f"{len(clock_data['tests']['localLookup']['possibleNonzero'])} of {clock_data['donorComparisons']}",
                ),
                ("Both settings", "Seed 1879"),
            ],
        )
    )
    ladder = json.loads((HERE / "calibration/dose_ladder/results.json").read_bytes())
    two = {
        r["donor"]: r
        for r in ladder["ladders"]
        if r["seed"] == 1879 and r["donor"] in (34, 37)
    }
    gates = [next(g for g in two[u]["gates"] if g["home"] == u) for u in (34, 37)]
    assert [g["predicted"][2] for g in gates] == [1, -1]
    assert [g["measured"][2] for g in gates] == [0, 0]
    matched = [two[37]["steps"][2], two[34]["steps"][3]]
    assert all(s["L"] == s["R"] for s in matched)
    assert ladder["equations"] == 136
    prefixes = json.loads(
        (HERE / "calibration/dose_ladder/prefix-results.json").read_bytes()
    )
    assert (prefixes["exposures"], prefixes["donors"]) == (1828, 76)
    assert len(prefixes["directMatches"]) == 76 and all(
        r["doses"] for r in prefixes["directMatches"]
    )
    matches = sum(len(r["doses"]) for r in prefixes["directMatches"])
    assert matches == 365 and prefixes["responseDimension"] == 0
    assert not prefixes["positiveGainUpperBound"]
    messages = json.loads(
        gzip.decompress(
            (HERE / "calibration/dose_ladder/local-messages.json.gz").read_bytes()
        )
    )
    assert len(messages) == 76
    full_ties = sum(
        any(a["deliveriesL"] == a["deliveriesR"] for a in r["attempts"])
        for r in messages
    )
    assert full_ties == 14
    assert all(
        ladder[k]["parameters"] == 70 and ladder[k]["responseDimension"] == 0
        for k in ("commonGain", "zeroPropagation")
    )
    frames.append(
        card(
            "Keep the clock gates fixed and add a third unit",
            "Keep the gates fixed for the next ticket. Across both openings, compare all 38 donors and twelve loadings with the two background preparations.",
            "All six outlets · named clock checks at collectors 35 and 34",
            stamps([s["L"] for s in matched]),
            "Both gates read zero on the third ticket. For every donor, at least one loading gives the same compact paid history and local funding in both backgrounds. Any score of these records that must respond oppositely at adjacent loads reads zero throughout.",
            [
                (
                    "Third ticket at donors 34 / 37",
                    "Predicted +1 / −1 · observed 0 / 0",
                ),
                ("Equal pair for donor 37 / donor 34", "Dose 3 / dose 4"),
                ("Original nonzero shifts surviving dose transfer", "0 of 76"),
                ("Equal compact histories in 1,828 exposures", matches),
            ],
        )
    )
    measurements = json.loads(
        gzip.decompress(
            (HERE / "calibration/dose_ladder/marginal-messages.json.gz").read_bytes()
        )
    )
    by_case = {(r["seed"], r["donor"], r["dose"], r["side"]): r for r in measurements}
    assert len(by_case) == 1824
    analysis = json.loads(
        (HERE / "calibration/dose_ladder/message-scores.json").read_bytes()
    )
    assert (
        analysis["compact"]["outputDimension"]
        == analysis["pages"]["outputDimension"]
        == 0
    )
    room = analysis["marks"]
    assert (
        room == analysis["both"]
        and room["outputDimension"] == 37
        and len(room["possible"]) == 52
    )
    left, right = [by_case[1879, 34, 4, s] for s in "LR"]
    assert left["journalSHA256"] == right["journalSHA256"]
    assert all(
        t["pages"] == r["pages"]
        for t, r in zip(left["heard"], right["heard"], strict=True)
    )
    first_l, first_r = left["heard"][0], right["heard"][0]
    assert first_l["payer"] == first_r["payer"] == 23
    assert (first_l["marks"], first_r["marks"]) == ([132, 128], [131, 128])

    def signature(r):
        return r["compact"], tuple(tuple(t["marks"]) for t in r["heard"])

    scores = {
        signature(by_case[tuple(v["example"])]): Fraction(v["value"])
        for v in room["example"]["nonzero"]
    }
    assert room["example"]["donor"] == [1879, 34]
    for seed in (1901, 1879):
        for donor in range(38):
            shifts = []
            for dose in range(1, 13):
                a, b = (
                    scores.get(signature(by_case[seed, donor, dose, s]), 0)
                    for s in "LR"
                )
                shifts.append(b - a)
            assert all(a == -b for a, b in zip(shifts, shifts[1:]))
            if (seed, donor) == (1879, 34):
                assert shifts == [1, -1] * 6
    held = json.loads((HERE / "calibration/dose_ladder/held-gate.json").read_bytes())
    assert held["enrolled"] == [1879, 34] and (
        held["oldShift"],
        held["predictedShift"],
        held["heldShift"],
    ) == ("-1", "1", "0")
    new = [c for c in held["cases"] if c["dose"] == 13]
    assert len(new) == 2 and all(not c["seen"] and c["score"] == "0" for c in new)
    frames.append(
        card(
            "Listen to the clock marks the payments carry",
            "Keep all twelve loadings. At each terminal payment, also read the Ada and Bea clock marks that arrived on earlier incoming tickets. Fit a score to the recorded settings.",
            "Collector 34 hears neighbouring payer 23 · donor 34 on seed 1879",
            "34’s fourth marginal ticket in both backgrounds: entry 143, credit 68, ordinal 25",
            "The journals and delivered pages agree. On 23’s first payment, 34 hears Ada at 132 in L and 131 in R, with Bea at 128 in both. The fixed table predicted +1 at dose 13. Both new inputs received its default score of zero, giving a shift of zero.",
            [
                (
                    "Donor 34’s fitted shifts at doses 1–12",
                    "+1, −1, repeated six times",
                ),
                (
                    "Settings permitting a nonzero equal response",
                    f"{len(room['possible'])} of 76",
                ),
                ("Independent response directions", room["outputDimension"]),
                ("Adjacent-load comparisons", prefixes["centralDoseComparisons"]),
            ],
        )
    )
    frames.extend(two_turn_cards())
    frames.append(side_contact_card())
    frames.append(source_probe_card())
    frames.append(occupied_catches_card())
    frames.append(moving_price_card())
    query = checked_readings("recovery/moving_price/return_query", "check.py", "verify")
    left = next(r for r in query["pairs"] if r["priority"] == r["branch"] == 0)
    frames.append(
        card(
            "Break the link between the donor and the capture",
            "First pay the catcher from 33358363. Next launch the scientific donor along a path that ends at the vacant 33358346. In the intact comparison a payment connects 33358346 to 33358363.",
            f"Catcher {left['catcher']} and the intermediate payer 33358363",
            "33358363 pays on credit 1 after an incoming transfer, or credit 0 with its own launch grant.",
            "The catcher can distinguish the three donor settings. All its later answers and the source assay agree even when a separate unit paid for the capture. The missing transfer is visible in the intermediate payer’s book.",
            [
                ("Grants with matching later records", query["matchedFullQueryStages"]),
                (
                    "Source imitated with donor withheld",
                    left["noDonor"]["matchedSources"][0],
                ),
                (
                    "Matching intact / interrupted flights",
                    f"{query['verifiedFlights']} / {query['interruptedFlights']}",
                ),
            ],
        )
    )
    bond = checked_readings(
        HERE.parents[1] / "particle_identification/matter/signed/field/reversed_bond",
        "check.py",
        "verify",
    )
    examples = [r for r in bond["examples"] if r["mode"] in ("LtoR", "RtoL")]
    source = examples[0]["source"]
    forward, reverse = (
        next(r for r in examples if r["source"] == source and r["mode"] == mode)
        for mode in ("LtoR", "RtoL")
    )
    issue = forward["meterIssue"]
    assert issue == reverse["meterIssue"]
    first, second = forward["meterReceipt"], reverse["meterReceipt"]
    assert first["entry"] == second["entry"] and first["credit"] == second["credit"]
    assert forward["fieldTicket"][0] == reverse["fieldTicket"][0][::-1]
    assert forward["delayedFirstLeg"] == reverse["delayedFirstLeg"]
    field_left, field_right = forward["fieldTicket"][0]
    frames.append(
        card(
            "Reverse one payment before releasing the work",
            f"Two grants at either empty endpoint produce one payment across {field_left} and {field_right}. "
            f"Each keeps one unit. Release from the same injector, {source}.",
            f"Work meter {forward['path'][-1]}",
            f"The meter receives at entry {first['entry']}, credit {first['credit']}, and pays "
            f"{issue['payee']} at entry {issue['entry']}, still at credit {issue['credit']}.",
            "The incoming payer switches when the current reverses. Repeating from the other side gives the same switch. "
            "With funding delayed, the release stops after its first payment. The later funding gives the meter the same receipt and work.",
            [
                ("Payer after left → right", first["payer"]),
                ("Payer after right → left", second["payer"]),
                ("Task price after either capture", "1 grant"),
                ("Task price with injector silent", "2 grants"),
            ],
        )
    )
    passages = checked_readings(
        HERE.parents[1] / "particle_identification/matter/signed/repeated_incidence",
        "check.py",
        "check",
    )
    local = [r for r in passages["examples"] if r["receiver"] == 32670726]
    intact = sorted(
        (r for r in local if not r["split"]), key=lambda r: r["earlierVisits"]
    )
    middle = intact[1]
    stopped = next(r for r in local if r["split"] and r["writer"] == middle["writer"])
    signs = [r["earlyMinusLate"] for r in intact]
    assert signs == [r["before"] for r in intact] == [0, -1, 1]
    assert middle["targetHits"] == stopped["targetHits"]
    launches = [
        r for r in passages["signedLaunches"] if r["receiver"] == middle["receiver"]
    ]
    assert {r["whole"] for r in launches} == {-1, 0, 1} and {
        r["work"] for r in launches
    } == {-1}
    frames.append(
        card(
            "Count what returns across the same bond",
            "Let a single release visit the receiver zero, one or two times before the common incoming payment. "
            "The release funds one task. Add one grant to pay a second task.",
            f"Receiver {middle['receiver']} and returning payer {middle['upstream']}",
            f"The receiver takes the common payment at credit {middle['commonIntakeCredit']} after one prior visit. "
            f"The payer issues at credit {middle['commonIssueCredit']} on the intact return and {stopped['commonIssueCredit']} after an independent grant.",
            "Counting a return to the payer as +1 on the first task and −1 on the second reads the receiver’s earlier visits. "
            "It gives the same answer when the return is broken and funded independently. Three differently measured donors also give the same answer at one prior visit.",
            [
                ("Early minus late after 0, 1, 2 visits", "0, −1, +1"),
                (
                    "Receiver credits at the common receipt",
                    ", ".join(str(r["commonIntakeCredit"]) for r in intact),
                ),
                ("Independent source reporters", passages["reporters"]),
                (
                    "Intact / interrupted exposures",
                    f"{passages['continuous']} / {passages['interrupted']}",
                ),
            ],
        )
    )
    incidence = (
        HERE.parents[1] / "particle_identification/matter/signed/repeated_incidence"
    )
    leads = checked_readings(incidence / "closed_leads", "read.py", "check")
    plus, minus = 32676884, 32676894

    def ask(first, mode):
        return next(
            r
            for r in leads["readings"]
            if r["first"] == first and r["mode"] == mode and r["asked"] == plus
        )

    held_plus, held_minus = (ask(z, "hold") for z in (plus, minus))
    paid_plus, paid_minus = (ask(z, "open") for z in (plus, minus))
    assert paid_plus["sourceAssay"] == 1 and paid_minus["sourceAssay"] == -1
    frames.append(
        card(
            "Let one donor answer the work meter",
            "After either donor has paid 32676891, the meter forwards once to 32676874. "
            "On fresh copies fund the positive donor again, either holding it or allowing one payment. Then pay 32676874 again from the meter.",
            "Receiver 32676874 and payer 32676891",
            f"The receiver records the completed task at its own credit {paid_plus['closingCreditAtK']}.",
            "If the selected donor paid earlier, its next payment goes elsewhere. If the other donor paid earlier, the selected donor now pays the meter and reduces its task price. Funding the donor while holding its door gives the same price for both source signs.",
            [
                (
                    "Door held · cost after + or −",
                    f"{held_plus['grantsAtJ']}, {held_minus['grantsAtJ']}",
                ),
                (
                    "Door opened · cost after + or −",
                    f"{paid_plus['grantsAtJ']}, {paid_minus['grantsAtJ']}",
                ),
                ("Positive donor’s reply after +", paid_plus["questionPaidTo"]),
                ("Positive donor’s reply after −", paid_minus["questionPaidTo"]),
            ],
        )
    )
    pairs = checked_readings(incidence / "matched_probe", "check.py", "checked")
    first, swapped = pairs["localPriceMatrices"]
    frames.append(
        card(
            "Exchange the routes of two signed probes",
            "Use the same six funding stations in both mountings. Release one unit from the source and one from the probe. "
            "Exchange the positive and negative probe routes. Each has eight paid contacts to a source station.",
            f"Receiver {pairs['detector']} pays {pairs['taskPayee']}",
            "The receiver starts at credit zero and counts one or two arrivals before attempting its task.",
            "Like signs cost an extra unit on the first guide. Opposite signs cost that unit on the exchanged guide. "
            "The price follows whether both releases made the same source station pay. Reversing the order of the two releases preserves the prices.",
            [
                ("Positive source · costs for probes +, −, 0", first[0]),
                ("Same source · exchanged guides", swapped[0]),
                ("Like-minus-unlike contrasts", pairs["signedDoubleDifferences"]),
                (
                    "Additional units for the blank / each single",
                    f"{pairs['paidTaskBlank']} / {pairs['paidTaskEachSingle']}",
                ),
            ],
        )
    )
    range_folder = incidence / "matched_probe" / "range_reading"
    marks = checked_readings(
        range_folder, "read_marks.py", "check", "marked-readings.json"
    )
    probe, source = pairs["probes"][0], pairs["sources"][0]

    def returns(caller, priority):
        return [
            x["callerFirstJointReceipt"]["credit"]
            for x in marks["settings"]
            if x["caller"] == caller and x["priority"] == priority
        ]

    frames.append(
        card(
            "Compare the positive probe’s marked echo and work price [OW-20]",
            "Prepare the same positive source and probe on both guides. On a signal copy give each "
            "a distinct message bit and fund only the caller. On a separate work copy pay the meter’s task.",
            f"Probe {probe}, source {source} and work meter {pairs['detector']}",
            "The caller counts incoming payments between its first question and its first receipt "
            "carrying both bits. The source answers on the first issue after receiving the question.",
            "The probe hears the same first return on its own clock, while the price changes when "
            "the two guides are exchanged. Removing the source’s reply mark erases the answer "
            "with every paid contact preserved. The reverse caller and the alternate priority can distinguish the guides.",
            [
                (
                    "Probe’s first marked return · straight, exchanged",
                    returns(probe, 0),
                ),
                (
                    "Price in additional units · straight, exchanged",
                    [first[0][0], swapped[0][0]],
                ),
                ("Source’s first marked return as caller", returns(source, 0)),
                (
                    "Probe’s first marked return at alternate priority",
                    returns(probe, 1),
                ),
            ],
        )
    )
    fixed = checked_readings(range_folder / "fixed_probe", "read.py", "check")
    control = fixed["bypassControls"][0]
    extras = (fixed["probe"], control["directExtraAt"])
    arms = [
        next(x for x in fixed["comparisons"] if x["guide"] == 0 and x["extra"] == e)
        for e in extras
    ]
    echoes = [
        next(
            x["receipt"]
            for x in fixed["loadedRanges"]["readings"]
            if x["guide"] == 0 and x["priority"] == 0 and x["extra"] == e
        )
        for e in extras
    ]
    frames.append(
        card(
            "Follow the work after reversing the probe’s measured sign [OW-20]",
            f"Put both grants at probe {probe}, or put its second grant directly at the neutral neighbour "
            f"{control['directExtraAt']}. Keep the source, straight guide and total funding fixed.",
            f"Probe {probe}, catcher {arms[0]['secondPath'][-1]} and 85 signed reporters",
            "On matched signal copies the funded probe counts incoming payments to the first marked answer.",
            "The two preparations have opposite measured signs. The next nine payments after the bypass coincide, "
            "and the catcher saves one grant in both trials. After capture, only the launching probe "
            "chooses a different payee in the signed assay.",
            [
                ("Probe preparation signs", [x["probeSign"] for x in arms]),
                ("First marked returns on the loaded probe", echoes),
                (
                    "Catcher’s first-task costs after arrival",
                    [x["catcherFirstPrices"][0] for x in arms],
                ),
                ("Probe’s next payees after capture", control["probeNextPayees"]),
            ],
        )
    )
    return dict(
        id="signed-source",
        title="Do extra and missing grants turn equally far?",
        rows=["OW-01", "OW-02", "OW-20"],
        preparation="Begin on whole Level 0, seed 1901. Shift one background grant from 0 to 1, withhold or double the unit at 8, and read all six collectors. On a separate Level 202 preparation, follow three sources through two switches to independent work witnesses.",
        scope="The records show how loading shifts the measured outlet, how two incoming payments divide the work, and how much work one common meter recovers after capture. Electric charge and rest energy of the moving excitation remain open.",
        frames=frames,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    replay = deck()
    raw = json.dumps(replay, ensure_ascii=False, indent=2) + "\n"
    p = HERE / "replay.json"
    if args.record:
        p.write_text(raw)
    assert raw == p.read_text()
    print(
        f"{len(replay['frames'])} signed-source cards match the outlet books and two-fork controls."
    )

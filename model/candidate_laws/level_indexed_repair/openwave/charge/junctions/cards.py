"""Build the junction supplement to the Collider's parked-charge replay."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def card(label, observer, clock, substrate, reading, values):
    return dict(
        label=label,
        observer=observer,
        clock=clock,
        substrate=substrate,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def common_history_cards():
    base = HERE / "return_probe"
    alternating = json.loads((base / "alternating/readings.json").read_bytes())
    serial = json.loads((base / "serial/readings.json").read_bytes())
    forecast = json.loads((base / "serial/forecasts.json").read_bytes())
    report = json.loads((base / "serial/report/readings.json").read_bytes())
    pooled = alternating["results"]["pooled"]["localGrants"]["budgets"]
    assert pooled[5]["origin"] == pooled[24]["origin"]
    alias = serial["examples"]["alternatingAlias"]
    first = next(row for row in alias["readers"] if row["hub"] == 0)
    start, stop = first["creditWindows"][0]
    assert first["creditWindows"][1] == [start, stop]
    menus = sum(forecast[k]["counts"]["all39Distinct"] for k in ("prior", "fresh"))
    cases = {(c["source"], c["control"]): c for c in report["cases"]}
    assert len(cases) == len(report["cases"]) == 7
    honest = [cases[src, "honest"] for src in (28, 31, None)]
    assert all(
        c["ackAt0"] == 1 and c["answerAt0"] == c["answerReceivedAt1"] for c in honest
    )
    a, b = [cases[src, "honest"] for src in (16, 19)]
    assert a["localCandidates"][1] == b["localCandidates"][1] == [16, 19]
    assert a["sentClass"] == b["sentClass"] and a["intakesAt0"] == b["intakesAt0"]
    assert a["ackAt0"] == b["ackAt0"] == 1
    flip, substitute = [cases[28, ctrl] for ctrl in ("flipped", "substitute")]
    assert flip["ackAt0"] == substitute["ackAt0"] == 0
    assert flip["ackCreditsAt0"] == substitute["ackCreditsAt0"]
    assert len({c["reportingUnits"] for c in cases.values()}) == 1
    return [
        card(
            "Alternate two observers’ questions on one history [OW-01]",
            "Observers 0 and 1 · 16 new Level 0 openings, both priorities",
            "Each counts the directions between its own grants. Its partner’s grant does not start a new interval in its book.",
            "After the release, give one unit to 0, let it clear, then give one to 1. Repeat for 24 challenges each and close each book with a local admission.",
            "Five challenges each give every identification this policy can make. Six grants each restore all holdings and ready doors. On opening 6000 donors 29 and 30 continue to give identical readings at both observers.",
            [
                (
                    "Unique donors",
                    f"{pooled[24]['origin'] - pooled[24]['blank']} of {alternating['scientificTrials']}",
                ),
                (
                    "Unique blanks",
                    f"{pooled[24]['blank']} of {alternating['blankTrials']}",
                ),
                (
                    "Issues / receipts during 24 challenges at either hub",
                    " / ".join(map(str, alternating["issuedAndReceivedDuring24"])),
                ),
            ],
        ),
        card(
            "Let observer 0 finish before observer 1 starts [OW-01]",
            f"Observers 0 and 1 · one continuous bank, opening {alias['seed']}",
            f"Observer 0, probe {first['firstDifference']}: receipt credit {start} to {stop} for both donors",
            "Observer 0 makes 162 cleared grants, restoring every ready door. Observer 1 counts 294 entries back from its first probe to recover its passive launch record, then makes its own probes.",
            "On the same opening where alternation leaves donors 29 and 30 tied, observer 0 now tells them apart by arrival order. The two observers’ first 24 responses each distinguish all 39 alternatives in every tested opening’s forecast.",
            [
                (
                    "Entries at observer 1 during 0’s block",
                    forecast["remoteEntryCount"],
                ),
                ("Fully separated 39-option forecasts", menus),
                ("Native uninterrupted histories verified", serial["trajectories"]),
            ],
        ),
        card(
            "Send the identification back for confirmation [OW-01]",
            "Observers 1 and 0 · opening 5007, standard priority",
            "The receiver compares its intakes in paired windows opened by its own admissions.",
            "Observer 1 sends a code for its possible donors. Observer 0 compares that list with its own, sends back the result and reads 1’s acknowledgement. Each transmission uses a supplied funding protocol.",
            "In the honest tests for donor 28, donor 31 and the blank, 1 received the inferred answers and 0 recorded three positive acknowledgements. Code 38 means blank.",
            [
                (
                    "Answers received at 1",
                    ", ".join(str(c["answerReceivedAt1"]) for c in honest),
                ),
                (
                    "Acknowledgement windows on 0’s clock",
                    " → ".join(map(str, honest[0]["ackCreditsAt0"])),
                ),
                ("Reporting units in each trial", honest[0]["reportingUnits"]),
            ],
        ),
        card(
            "Send the same report for two different donors [OW-01]",
            "Observer 1 sends to observer 0 · alternating preparation, opening 6000",
            "0 reads the same twelve intake counts in both reports. Its earlier local book differs.",
            "Observer 1’s book allows donors 16 and 19 in either trial. It sends their common class code to 0. Each observer retains its own earlier probe record.",
            "On the first history 0’s candidates intersect the reported pair only at 16. On the second they intersect only at 19. Observer 1 receives and acknowledges each distinct answer.",
            [
                ("Code sent by 1 in both trials", a["sentClass"]),
                ("0’s candidates · donor 16", str(a["localCandidates"][0])),
                ("0’s candidates · donor 19", str(b["localCandidates"][0])),
                (
                    "Answers received at 1",
                    f"{a['answerReceivedAt1']} and {b['answerReceivedAt1']}",
                ),
            ],
        ),
        card(
            "Test a wrong report with the same funding [OW-01]",
            "Observers 0 and 1 · two controls with donor 28, opening 5007",
            "Negative acknowledgements reach 0 in the opposite intake order from the honest case.",
            "In one trial flip one bit of 1’s report. In the other, substitute the valid report for 31, which 0’s own book still allows.",
            "The flipped report gives 0 an empty intersection. Substitution gives the plausible but wrong answer 31. In both cases 1 receives the answer, rejects it against its own book, and delivers the negative acknowledgement to 0.",
            [
                (
                    "Flipped code / returned answer",
                    f"{flip['sentClass']} / {flip['answerReceivedAt1']} (inconclusive)",
                ),
                (
                    "Substituted code / returned answer",
                    f"{substitute['sentClass']} / {substitute['answerReceivedAt1']}",
                ),
                (
                    "Negative acknowledgement windows on 0’s clock",
                    " → ".join(map(str, flip["ackCreditsAt0"])),
                ),
            ],
        ),
    ]


def build():
    primary = json.loads((HERE / "readings.json").read_bytes())
    returning = json.loads((HERE / "return_probe/readings.json").read_bytes())
    held = json.loads((HERE / "return_probe/held/readings.json").read_bytes())
    one, pair, outside = [
        primary["examples"][k] for k in ("single", "double", "outside")
    ]
    stats = primary["counts"]["held/standard"]
    later = returning["examples"]["4"]
    six = held["counts"]["all"][6]
    cycle = json.loads(
        (HERE / "return_probe/held/full_cycle/readings.json").read_bytes()
    )
    witness = json.loads(
        (HERE / "return_probe/held/full_cycle/witnesses.json").read_bytes()
    )
    latest = witness["witnesses"]["both/chronological/latest"]
    reader = next(
        row
        for row in latest["readers"]
        if row["firstDistinct"] == latest["firstDifference"]
    )
    credit = reader["localCreditWindows"][0]
    return dict(
        id="parked-charge",
        rows=["OW-01"],
        frames=[
            card(
                "Follow the odd response through Ada [OW-01]",
                f"Ada (0), complete Level 0, opening {one['seed']}",
                f"Ada receives from {one['payers'][0]} at credit {one['lastCredit']}",
                "One grant moves freely from a neighbour into the junction. No further funding enters the flight.",
                "All six calibrated parities move with the payable unit across the next contact. The original holder, Ada and the exit receiver can each pay one task on separate copies at their respective cuts.",
                [
                    ("First payer", one["donors"][0]),
                    ("Next payee", one["payees"][0]),
                    ("Held singles exiting by another spoke", stats["differentExit"]),
                ],
            ),
            card(
                "Reunite two odd inputs [OW-01]",
                "Ada (0), same opening",
                f"Ada credits {pair['firstCredit']} and {pair['lastCredit']}",
                "Two distinct neighbours send one unit apiece. Ada can now pay two different neighbours without further funding.",
                "The combined binary reading is even. If two equal outgoing responses came from one odd input, the initial odd reading would have to remain elsewhere.",
                [
                    ("Paying neighbours", str(pair["payers"])),
                    ("Grant-free tasks", pair["arrivalTasks"]),
                    ("Outgoing payees", str(pair["payees"])),
                ],
            ),
            card(
                "Return to a source outside the junction [OW-01]",
                f"Observer {later['hub']}, complete Level 0, opening {later['seed']}",
                "Four separately admitted and cleared local test grants after the scientific flight",
                "A direct grant and an exterior grant give the same first payment at the centre. Their remote ready doors differ.",
                "The first three challenges also give identical local words. The fourth distinguishes the alternatives when the next admission closes its reading.",
                [
                    ("Direct donor", later["leaf"]),
                    ("Exterior donor", later["exterior"]),
                    ("Direct entries", len(later["directWord"])),
                    ("Exterior entries", len(later["exteriorWord"])),
                ],
            ),
            card(
                "Withhold the source address [OW-01]",
                "Observer 0 or 1, complete Level 0, 64 new openings",
                "Local admissions close each of six successive challenges",
                "The solitary grant can originate at any of 38 stations. The forecast uses the cold paid directions at all working stations.",
                "Both hubs independently reproduce the forecast words on their own copies. Several sources still give the same answers. Counts here condition on one scientific grant.",
                [
                    ("Scientific settings", held["releases"]),
                    ("Unique source parity", six["uniquePanel"]),
                    ("Unique donor", six["uniqueOrigin"]),
                    ("Settings matching a blank", six["matchesBlank"]),
                ],
            ),
            card(
                "Read the order on two matched copies [OW-01]",
                "Observers 0 and 1 on separate copies, complete Level 0",
                f"Observer {reader['hub']} credits {credit[0]} to {credit[1]} on challenge {latest['firstDifference']}",
                "Each centre probes a different repeat of the same hidden launch. Two origins produce matching responses at both centres through 23 grants.",
                "On the 24th challenge, observer 1 counts three arrivals for either origin. The orders of the three doors are reversed. Across the tested openings every pair of origins, including the blank, is distinguishable by this point.",
                [
                    ("Latest pair of origins", str(latest["origins"])),
                    (
                        "Fully separated 39-option menus",
                        cycle["counts"]["both"]["chronological"]["menusFullyResolved"],
                    ),
                    (
                        "Native full-cycle control trajectories",
                        witness["nativeTrajectories"],
                    ),
                ],
            ),
            *common_history_cards(),
        ],
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    s = json.dumps(build(), indent=2, ensure_ascii=False) + "\n"
    p = HERE / "replay.json"
    if args.record:
        p.write_text(s)
    assert p.read_text() == s

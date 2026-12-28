"""Render the measured outlet books and the blind source-clock forecast."""

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "local_service"))
from screening.read import read as gate_readings  # noqa: E402


def frame(label, substrate, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def cards(read, books, diag, held):
    a, b = read["arms"]
    pair = a["display"]["outlets"]
    assert pair == b["display"]["outlets"] == [34, 35]
    marked = books[0]
    pulses = marked["serial"][0]["steps"]
    control = diag["sourceCredits"]
    h = held[0]["witness"]
    totals = sum(sum(r["correct"]) for r in held)
    frozen = sum(sum(r["preProbeCorrect"]) for r in held)
    frames = [
        frame(
            "Calibrate three independent releases",
            "On a fully settled Level 0 sphere, prepare the medium with counted grants at 0 and 1. Release a single unit at 0, 1 or 8.",
            "Sources 0, 1 and 8 and the six collecting-door operators",
            "Each station counts its own receipts. Every exposure ends at clearance.",
            "The same six outlet totals are recovered by adding the single-source counts in every one of the eight source settings.",
            ("Prepared profiles per opening", a["profiles"]),
            ("Openings", 2),
            (
                "All sources open · counts at 32–37 on first opening",
                a["meanCountNumerators"][7],
            ),
        ),
        frame(
            "Let 34 and 35 compare their counts",
            "Test each pair of sources, then release all three. Count every pair consisting of one terminal debit at 34 and one at 35.",
            "Stations 34 and 35",
            "Number-resolving terminal books between opening and clearance",
            "A common free propagation model with unchanged pair preparations predicts that the three-source count equals the sum of the two-source counts.",
            ("Two-source counts", a["display"]["controls"]),
            ("Forecast", a["display"]["forecast"]),
            ("Observed", a["display"]["measured"]),
        ),
        frame(
            "Repeat the same comparison on another opening",
            "Settle the independent seed-1901 sphere and run every source setting on its 972 enrolled profiles.",
            "Stations 34 and 35 and the four remaining outlets",
            "The scoring counts debits across each complete exposure.",
            "The same pair again falls below its forecast. The redistribution across all 21 possible outlet pairs preserves the six individual means.",
            ("Two-source forecast", b["display"]["forecast"]),
            ("Three-source reading", b["display"]["measured"]),
            (
                "Total variation · first and second openings",
                f"{a['distance']}, {b['distance']}",
            ),
        ),
        frame(
            "Why a sequence of single releases forecasts the outcome",
            "On the first display preparation each source alone pays outlet 34. Allow the medium to change after each successive release.",
            "32, 34 and 35",
            " · ".join(
                f"{r['exit']['site']} credits {r['exit']['credit']}" for r in pulses
            ),
            "The joint release and each separately cleared ordering pay the same three outlets. Calibrating the profile after each single release predicts the joint occupations in both censuses.",
            (
                "Outlets in the recorded serial order",
                [r["exit"]["site"] for r in pulses],
            ),
            ("Collector ordinals", [r["exit"]["ordinal"] for r in pulses]),
        ),
        frame(
            "Read the medium using only observer 0’s clock",
            "Release one probe at 0, wait for clearance and repeat. Keep the increase in 0’s own receipt count between marked grants.",
            "Observer 0",
            "Relative receipt counts, with the initial reading withheld",
            "Two enrolled preparations have the same first fifteen readings. The sixteenth distinguishes them, completing a dictionary for all 1,944 preparations.",
            ("Distinct 15-probe records", control["previousDistinct"]),
            ("Distinct 16-probe records", control["distinct"]),
            ("Sixteenth readings in the surviving pair", control["firstDifference"]),
        ),
        frame(
            "Forecast a new four-unit release",
            "Give the predictor only the 16 clock increases. Use the single-release calibration to account for the probe payments, then predict two new four-unit settings.",
            "Observer 0 and collecting stations 32–37",
            f"0 ends its probe train at credit {h['afterProbeCredit']} in the displayed trial",
            "Both six-outlet forecasts were frozen before either four-unit result was read. A control consults the profile from before the probes disturbed it.",
            ("Counts for grants (2, 1, 1) at (0, 1, 8)", h["outcomes"][0]["counts"]),
            ("Counts for grants (1, 2, 1)", h["outcomes"][1]["counts"]),
            ("Correct full outlet records", f"{totals} / {totals}"),
            ("Correct with the pre-probe profile", f"{frozen} / {totals}"),
        ),
    ]
    first, second = gate_readings()
    w = first["witnesses"]["2"]
    assert w["joint"][0]["forecast"] == second["witnesses"]["2"]["joint"][0]["forecast"]
    frames.append(
        frame(
            "Open the second gate without another grant",
            "On the same whole sphere, release 193 units from station 2 while receivers 0 and 1 store their arrivals. Then let 1 pay again.",
            "Observers 0 and 1",
            f"Their joint readings close on credits {w['firstCutCredits'][0]} and {w['firstCutCredits'][1]}",
            "Two calibration releases forecast both counts. Work retained at 1 can reach 0 when 1 reopens. The measured cross-response predicts the increase at 0's own clock.",
            (
                "At 0 · forecast and observed",
                f"{w['joint'][0]['forecast'][0]}–{w['joint'][0]['forecast'][1]} / {w['joint'][0]['count']}",
            ),
            (
                "At 1 · forecast and observed",
                f"{w['joint'][1]['forecast'][0]}–{w['joint'][1]['forecast'][1]} / {w['joint'][1]['count']}",
            ),
            ("Extra at 0 · forecast", "–".join(map(str, w["laterAt0"]["forecast"]))),
            ("Extra at 0 · observed", w["laterAt0"]["count"]),
        )
    )
    patch = HERE.parent / "local_service" / "screening" / "level202"
    evidence = json.loads((patch / "readings.json").read_text())
    inverse = evidence["singleSourcePositiveIntegerDose"]
    first_source, second_source = (inverse[str(s)] for s in (3, 7))
    frames.append(
        frame(
            "Identify a single funded station on Level 202",
            "On the bounded patch, 0 and 5 hold their arrivals. One forwarding station is funded. Its address, grant size and opening door are withheld from the reader.",
            "Observers 0 and 5",
            "Opening receipt credits " + " and ".join(map(str, evidence["gateOpeningCredits"])),
            "Compare both receipt counts with every forwarding station allowed by the earlier contact books. On these two exposures, each pair leaves one address compatible with any positive integer grant.",
            ("Eligible single sources", first_source["allForwardingStations"]),
            ("Receipts at 0 and 5 · first release", first_source["counts"]),
            ("Compatible station · first release", ", ".join(first_source["candidatesAtObservedCounts"])),
            ("Receipts at 0 and 5 · second release", second_source["counts"]),
            ("Compatible station · second release", ", ".join(second_source["candidatesAtObservedCounts"])),
        )
    )
    mixtures = json.loads((patch / "mixture" / "readings.json").read_text())
    imitation = mixtures["mixtureReports"][0]
    required_at_seven = next(
        bound["minimumWithAnyHands"]
        for bound in mixtures["target"]["7"]["bounds"]
        if bound["sites"] == [7] and "grantBudget" not in bound
    )
    frames.append(
        frame(
            "Allow several stations to fund the same release",
            "Keep both gates and their original opening. Fund stations 7 and 18 together. Repeat with their service order reversed.",
            "Observers 0 and 5",
            "In both orders their clocks close at " + " and ".join(map(str, imitation["endCredits"])),
            "The mixed release reproduces the counts previously recorded with funding only at 3. Each gate can distinguish this preparation by the payer on its first receipt. For the other count pair the contact bounds require funding at 7 even with arbitrarily many donors.",
            ("Grants at 7 and 18", [mixtures["mixtureFunding"][str(s)] for s in (7, 18)]),
            ("Same two counts as the release at 3", imitation["counts"]),
            ("First payers at gates 0 and 5 · single source", imitation["originalFirstPayers"]),
            ("First payers · mixed sources", imitation["mixtureFirstPayers"]),
            ("Minimum units funded at 7 for the other pair", required_at_seven),
        )
    )
    passive = json.loads((patch / "mixture" / "passive" / "readings.json").read_text())
    ordinary = passive["observations"]["source3"]["reading"]
    mixed = passive["observations"]["mixture"]["reading"]
    frames.append(
        frame(
            "Ask a third observer who kept paying",
            "On the same exposures, observer 19 keeps all its doors open. Its three neighbours can each verify their payments to 19.",
            "Observers 0, 5 and 19",
            "Each reads the increase in its own receipt credit between opening and clearance.",
            "The first two counts are identical. Adding the count at 19 establishes a minimum contribution from station 3 on the first preparation, even if any number of other stations also supplied work.",
            ("Receipts at 0, 5, 19 · first release", ordinary["receipts"]),
            ("Receipts at 0, 5, 19 · fitted imitation", mixed["receipts"]),
            ("Minimum units supplied at 3 · first release", ordinary["station3Minimum"]),
            ("Minimum certified by this score · imitation", mixed["station3Minimum"]),
        )
    )
    payer_evidence = json.loads((patch / "payer" / "readings.json").read_text())
    receipts = {e["preparation"]: e for e in payer_evidence["exposures"]}
    original, control = receipts["sole3"], receipts["mixture"]
    frames.append(
        frame(
            "Read the payer on 0’s own receipts",
            "Keep 0 and 5 waiting. At 0, count separately the receipts from neighbours 3 and 7. Use the contacts calibrated before the releases.",
            "Observer 0",
            f"Both exposures close at 0’s credit {original['gateClosingCredit']:,}",
            "Both releases reach the same closing credit. Keeping the payer on each receipt lets 0 bound where work entered even with unknown total funding, any number of donors and unknown initial door directions.",
            ("Received from 3 and 7 · first release", original["payerCounts"]),
            ("Minimum units admitted at 3", original["bounds"][0]["minimumWithAnyHands"]),
            ("Received from 3 and 7 · mixed release", control["payerCounts"]),
            ("Minimum units admitted at 7", control["bounds"][1]["minimumWithAnyHands"]),
        )
    )
    signs = json.loads((patch / "source_assay" / "readings.json").read_text())
    control = signs["selectedControl"]
    passive = signs["passive"]
    frames.append(
        frame(
            "Test the signs of three equally funded sources",
            "Keep 0 and 5 waiting on bounded Level 202. Admit five units at one of three stations, measure the ternary source inventory on a copy and offer each gate one unfunded task on its own copy.",
            "Observers 0 and 5, with a separate pooled source assay",
            f"0 pays 5 at credit {control[0]['tasks'][0]['credit']:,} and 5 pays 0 at credit {control[0]['tasks'][1]['credit']:,}.",
            "The source signs span all three values. Both gates received the same compact tickets and could pay the same tasks on all three releases. Observer 61 distinguished the three preparations by its clock, then failed to predict the sign at the remaining sources.",
            ("Funded stations", [r["station"] for r in control]),
            ("Measured source increments", [r["inventory"] for r in control]),
            ("Payers at 0 and 5", [p[0] for p in signs["returningPayers"]]),
            ("Held clock test · wrong / unfamiliar", f"{passive['all']['wrong']} / {passive['all']['unseen']}"),
        )
    )
    neutral = json.loads((patch.parent / "neutral_field" / "readings.json").read_text())
    trial = neutral["1879"]
    tasks = trial["tasks"]
    circulation = [
        sum(x != 0 for x in neutral[seed]["oneUnitNeutral"]["cyclePeriods"].values())
        for seed in ("1879", "1901")
    ]
    exchanged = frame(
        "[OW-20] Exchange the donors and the task readers",
        "On two complete Level 0 openings, use grants of 162 units at 0 and 1 to predict what happens when a grant of 6,480 units moves from 3 to 2 on fresh copies.",
        "Observer 11 counts receipts from 0. Observer 10 counts receipts from 1.",
        "Each receiver reads its own book from the settled opening through clearance.",
        "Both openings gave the predicted changes in paid work. The full-turn current agreed around every circuit. One-unit grants gave different readings along two routes between the same stations.",
        *[(f"Observer {task['receiver']} · predicted / recorded change",
           f"{task['predictedChange']:+,} / {task['observedChange']:+,}") for task in tasks],
        ("Independent circuits with zero full-turn sum", trial["cycleRank"]),
        ("One-unit circuits with nonzero sum · 1879 / 1901", " / ".join(map(str, circulation))),
    )
    exchanged["evidence"] = "https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/level_indexed_repair/experiments/local_service/screening/neutral_field/README.md"
    frames.append(exchanged)
    probe = json.loads((patch.parent / "neutral_field" / "probe" / "readings.json").read_text())
    first, second = probe["1879"], probe["1901"]
    held_counts = second["heldReceipts"]
    signed_work = frame(
        "[OW-01, OW-20] Add a probe with either measured sign",
        "Fund 22 or 28 with 2,161 units. Give 26 or 30 one probe unit, then repeat with source alone, probe alone and blank.",
        "Observer 7 counts payments from 2. Observer 11 counts payments from 0. The working stations pool their door readings for the sign assay.",
        "On opening 1901, observer 7 starts at credit 91. Observer 11 starts at 97 and closes at 1,741 in all four joint exposures.",
        "The 180 extra payments at 7 also arrived without the probe. On opening 1901 the source removed one payment that 11 would receive from the probe alone, for all four sign combinations.",
        ("Received at 7 · source 22 / 28", " / ".join(str(held_counts[f"{s}/2161/26"]["7"]["receiptCount"]) for s in (22, 28))),
        ("Measured source signs · 22 / 28", " / ".join(f"{second['assays'][f'{s}/2161/0']:+d}" for s in (22, 28))),
        ("Measured probe signs · 26 / 30", " / ".join(f"{second['assays'][f'0/0/{p}']:+d}" for p in (26, 30))),
        ("Doors sensitive to probe reversal at source 22 · 1879 / 1901",
         " / ".join(str(a["workingDoorsAffectedByProbeReversalAtSource"]["22"]) for a in (first, second))),
    )
    signed_work["evidence"] = "https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/level_indexed_repair/experiments/local_service/screening/neutral_field/probe/README.md"
    frames.append(signed_work)
    deposits = json.loads((HERE.parent / "particle_identification/three_deposits/readings.json").read_bytes())
    remote = deposits["uninterrupted"]["6"]
    capture = frame(
        "Release the three sources together or in sequence",
        "On a separate bounded Level 202 guide, three sources fund one unit each. After clearance, three catchers receive one task grant apiece.",
        "Hub 1841 and witnesses 332, 1890 and 304",
        "1841 first pays at credit 3 for joint release and credit 1 for serial release. Each witness confirms at its own first credit.",
        "The jointly released deposits use six fewer transfers than singles on reset copies. Serial releases on one continuing bank save the same six. Three extra round trips at the hub account for the difference.",
        ("Joint transfers", remote["jointTransfers"]), ("Same bank, separate releases", remote["serialTransfers"]),
        ("Three reset singles", remote["resetSoloTransfers"]),
        ("Remote task", f"{remote['catcher']} → {remote['witness']}"),
    )
    capture["evidence"] = "../particle_identification/three_deposits/README.md"
    frames.append(capture)
    broken = deposits["sixContactExample"]
    stop, restart = broken["3/0"], broken["3/1"]
    assert stop["taskReceipts"] == [332, 1890] and restart["taskReceipts"] == [332, 1890, 304]
    extract = frame(
        "Interrupt the six-contact extraction",
        "Leave relay 380 vacant. After the branch stops there, withhold or supply one grant at 380 and give the three catchers their usual tasks.",
        "Companion witnesses 332 and 1890, and remote witness 304",
        "Each successful task is confirmed on that witness’s first receipt",
        "One grant at the break buys the remaining three transfers. Both companions still pay. The same grant threshold holds with only the remote source present.",
        ("Remaining transfers · grant withheld / supplied", f"{stop['afterCue']} / {restart['afterCue']}"),
        ("Witnesses with the grant withheld", "332, 1890"), ("With the grant supplied", "332, 1890, 304"),
    )
    extract["evidence"] = capture["evidence"]
    frames.append(extract)
    return dict(
        id="three-source",
        title="Can one observer forecast four released units?",
        rows=["OW-01", "OW-04", "OW-07", "OW-13", "OW-16", "OW-20", "OW-22", "OW-30"],
        preparation="Two whole Level 0 openings, each with 972 enrolled preparations. Three independently funded homes and six collecting doors. Observers 0 and 1 hold arrivals on the small sphere. Separate bounded Level 202 experiments test receivers 0 and 5, and a three-branch release at hub 1841.",
        scope="Tests how preparing and probing the medium changes particle coincidences. A common two-particle response requires consistent pair inputs and detectors. Exchange sign, mass and dispersion remain unmeasured. The three-deposit comparison tests whether transfer savings and separation costs distinguish binding.",
        frames=frames,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()

    def read(path):
        return json.loads((HERE / path).read_text())

    doc = cards(
        read("readings.json"),
        read("books.json"),
        read("probe-readings.json"),
        [read(f"held-{seed}.json") for seed in (1879, 1901)],
    )
    path = HERE / "replay.json"
    out = json.dumps(doc, indent=2, ensure_ascii=False) + "\n"
    if args.record:
        path.write_text(out)
    else:
        assert path.read_text() == out
    print(f"Verified {len(doc['frames'])} frames")

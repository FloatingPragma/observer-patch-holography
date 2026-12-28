"""Export the receiver-clock and target comparisons from the verified scattering books."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def values(pairs):
    return [dict(label=label, value=str(value)) for label, value in pairs]


def conditioning_frames():
    folder = HERE / "conditioning"
    result = runpy.run_path(str(folder / "read.py"))["check"]()
    stored = json.loads((folder / "readings.json").read_bytes())
    assert json.loads(json.dumps(result)) == stored
    records = result["initialReadings"]
    negative, zero, positive = (records[str(sign)] for sign in (-1, 0, 1))
    first = negative["coarsePayersAt0"]
    assert first == positive["coarsePayersAt0"] == [5, 11] and zero["coarsePayersAt0"] == [11, 5]
    sham_credits = [r["programs"]["none"][0]["signalCreditAt5"] for r in (negative, zero, positive)]
    rejected = []
    for k in range(3):
        tests = [records[str(sign)]["filters"][str(k)] for sign in (-1, 0, 1)]
        excluded, = (sign for sign, test in zip((-1, 0, 1), tests) if not test["accepted"])
        rejected.append(excluded)
        assert [test["finalSign"] for test in tests] == [-1, 0, 1]
        assert len({tuple(test["orderAt0"]) for test in tests if test["accepted"]}) == 1
    return [
        dict(label="Keep both signs behind the same yes answer",
             substrate="On each one-unit resident, observer 5 reads the sign. Mount a reporter that sends 5 then 11 to 0 for a nonzero sign, and reverses them for zero. Leave the target untouched during an equal-clock sham.",
             observer="Observer 0 reads the coarse answer. Observer 5 measures the resident again.",
             clock="Read the later payment from 8 on 5’s own clock. Both nonzero preparations give the same compact report to 0.",
             reading="Observer 0 learns that the sign is nonzero. Observer 5 can still distinguish which of the two signs the resident retained.",
             values=values([("Incoming payers at 0 for either nonzero sign", first),
                            ("Incoming payers for zero", zero["coarsePayersAt0"]),
                            ("Later credits at 5 for −1, 0, +1", sham_credits)]),
             evidence="conditioning/README.md"),
        dict(label="Turn the target, ask the same question, and undo the turn",
             substrate="Apply zero, one or two paid turns before the nonzero reporter. Undo the turns after the report. Observer 5 makes a final fine reading on the same resident.",
             observer="Observer 0 compares accepted reports. Observer 5 checks each restored resident.",
             clock="Each intervention stage buys three receipt credits at 5. The final fine reading ends on 5’s credit 50.",
             reading="For each setting, the two accepted residents have the same complete compact history at 0 and distinct final readings at 5. The three settings and their complements test all six nonconstant yes/no questions on this roster. Relative phase between accepted residents remains unmeasured.",
             values=values([("Rejected initial sign after 0, 1, 2 turns", rejected),
                            ("Final arrival credits for −1, 0, +1", [r["filters"]["0"]["finalSignalCreditAt5"] for r in (negative, zero, positive)]),
                            ("Turned-filter branches across both priorities", result["transformedFilterBranches"]),
                            ("Fine readings on those branches", result["additionalFilterReadings"])]),
             evidence="conditioning/README.md"),
    ]


def deck():
    result = runpy.run_path(str(HERE / "read.py"))["check"]()
    assert result == json.loads((HERE / "readings.json").read_bytes())
    samples = [result["cases"][str(dose)] for dose in range(4)]
    signs = [s["before"]["ternary"] for s in samples]
    early, late, aligned = [
        [s["arms"]["burst6/" + setting] for s in samples] for setting in ("1", "10", "ack")
    ]
    at_issue = [a["atEmission"] for a in early]
    assert [a["ternary"] for a in at_issue] == signs

    def contrasts(rows):
        return " and ".join(f"{rows[i]['interactionInHundredths'][0]/100:.2f} to "
                            f"{rows[i]['interactionInHundredths'][1]/100:.2f}" for i in (0, 3))

    feedback = aligned + [s["arms"]["burst3/ack"] for s in samples[1:]]
    assert all(a["referenceCreditAt5"] == a["signalCreditAt5"] + 1 for a in feedback)
    assert all(a["powersInHundredths"]["both"] == [350, 399] for a in feedback)
    repeated = [sample["consecutive"] for sample in samples[1:]]
    second_ticks = [r["signalCreditAt5"] - r["openingCreditAt5"] for r in repeated]
    trained = {s["arms"]["burst3/1"]["signalCreditAt5"]: s["before"]["ternary"] for s in samples[1:]}
    assert [trained[t] for t in second_ticks] == [r["inferredSign"] for r in repeated] == signs[1:]
    for sample in samples[1:]:
        for setting in ("1", "10", "ack"):
            burst = sample["arms"]["burst3/" + setting]
            sequential = sample["arms"]["return/" + setting]
            assert burst["after"] == sequential["after"] == sample["before"]
            assert burst["atEmission"]["ternary"] == sample["before"]["ternary"]
            assert sequential["atEmission"]["ternary"] == -1
    return dict(
        id="target-sign", title="Can an optical return identify a target’s signed inventory?",
        rows=["OW-01", "OW-14", "OW-20"],
        preparation="Use the complete Level 0 sphere. Give station 8 zero to three preparation units and place the remainder of the same three-unit budget at three quiet stations as needed. Measure 8 on a separate copy.",
        scope="Arrival times read the ternary inventory on the calibrated one-resident roster. A comparison with a vacant preparation and a reference aligned to the return delimit that identification. The physical electric charge remains open.",
        frames=[
            dict(label="Assay the target on the emitting cut",
                 substrate="Station 25 pays 8 six times before release. On a copy taken just before 8 pays 5, separately measure 8’s holding and next paid door.",
                 observer="Target station 8 and receiver 5",
                 clock="Read on 5’s fourteen receipt credits. In this first comparison station 0 supplies a reference on credit 1.",
                 reading="Doses zero and one still have opposite signed inventories when 8 emits. Their complete scientific payment words agree, including the target receipt at 5.",
                 values=values([("Preparation units at 8", "0, 1, 2, 3"),
                                ("Ternary readings before the 8-to-5 payment", [a["ternary"] for a in at_issue]),
                                ("Holdings on those emitting cuts", [a["holding"] for a in at_issue]),
                                ("Credits at 5 for the payment from 8", [a["signalCreditAt5"] for a in early])])),
            dict(label="Compare two targets with the same positive reading",
                 substrate="Keep the early reference. On copies of each cut, open the target and reference pickup gates both together and separately. Include a dark gate.",
                 observer="Receiver 5 and threshold witness 0",
                 clock="The reference reaches 5 at credit 1. The target pays on credit 14 after dose zero and credit 7 after dose three. Witness 0 receives each threshold report on its own credits 1 and 2.",
                 reading="Subtracting both single powers from the pair and adding the blank gives opposite signs. An equal signed inventory at the target permits very different return times.",
                 values=values([("Signed inventories at doses 0 and 3", [signs[0], signs[3]]),
                                ("Four-shutter contrasts at the two doses", contrasts(early))])),
            dict(label="Open the held target with a later reference",
                 substrate="Move the reference to the tenth slot in the common pilot train. Hold dose three until the other three early and late comparisons have been read.",
                 observer="Receiver 5 and its independently paid threshold witness 0",
                 clock="The return arrives after the late reference for dose zero and before it for dose three. Both are four credits away on 5’s clock.",
                 reading="Both contrasts are negative. A single real target value times a gain for each timing cannot fit all four signs. Pulse timing can explain the change.",
                 values=values([("Actual reference credits at 5, doses 0 and 3", [late[i]["referenceCreditAt5"] for i in (0, 3)]),
                                ("Actual target credits at 5", [late[i]["signalCreditAt5"] for i in (0, 3)]),
                                ("Four-shutter contrasts at the two doses", contrasts(late))])),
            dict(label="Check the resident on the emitting cut as well as after the probe",
                 substrate="Use one of three resident preparations. Give 8 three payments and let it issue three. Compare interleaving the payments with admitting all three before emission.",
                 observer="Station 8 and the receivers of its independent holding and next-door assays",
                 clock="Assay copies of three local cuts at 8, before illumination, immediately before 8 pays 5, and after its third outward payment.",
                 reading="Both schedules restore the opening holdings and doors. The interleaved schedule gives the same negative sign at emission for all three residents. The burst preserves their three different signs on the actual emitting cut.",
                 values=values([("Opening ternary inventories", signs[1:]),
                                ("At emission with interleaving", [s["arms"]["return/1"]["atEmission"]["ternary"] for s in samples[1:]]),
                                ("At emission after all three inputs", [s["arms"]["burst3/1"]["atEmission"]["ternary"] for s in samples[1:]])])),
            dict(label="Let the arriving target payment start the reference",
                 substrate="Receiver 5 acknowledges the payment from 8 by paying 0. Use 0’s immediate return as the reference. Repeat with three resident targets that retain the same independently assayed holding and ready door after illumination.",
                 observer="Receiver 5 and threshold witness 0",
                 clock="In each preparation the reference follows the target on the very next receipt credit at 5. Witness 0 compares its threshold payers on credits 2 and 3.",
                 reading="At this identical measured spacing, every preparation gives the same power bracket. The mounted pickup responds to the timing of the ordinary return. These readings do not identify a target’s electric sign.",
                 values=values([("Assayed burst preparations per priority", len(feedback)),
                                ("Paired power on every aligned preparation", "Above 3.50 and at most 3.99 single-pulse units"),
                                ("Science exposures across both priorities", result["scienceExposures"]),
                                ("Paid threshold tests", result["terminalReports"])])),
            dict(label="Read the resident again without resetting it",
                 substrate="Keep each of the three one-unit targets after its first train restores it. Run a second train on that same target and move the reference from pilot slot 1 to slot 10.",
                 observer="Receiver 5, checked against the independent assay at target 8",
                 clock="The second window runs from 5’s credit 14 through credit 28. Subtract the opening credit from the arrival of the ordinary payment from 8.",
                 reading="The first train’s timing calibration identifies all three inventories again. It works on the one-resident roster. The vacant preparation in the first comparison shares a return time with an oppositely signed resident.",
                 values=values([("Elapsed receiver credits in the second window", second_ticks),
                                ("Predicted ternary readings", [trained[t] for t in second_ticks]),
                                ("Independently assayed on the second emitting cut", [r["atEmission"]["ternary"] for r in repeated]),
                                ("Held repeats across both intake priorities", len(repeated) * result["priorities"])])),
            *conditioning_frames(),
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Eight target-sign frames match the native receipts and independent assays.")

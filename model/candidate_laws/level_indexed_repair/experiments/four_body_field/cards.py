"""Build the public collider frames directly from enrolled observer comparisons."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def frame(label, substrate, observer, clock, reading, *values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[dict(label=k, value=str(v)) for k, v in values])


def cards():
    order = read("threshold-readings.json")
    metrics = read("metric-summary.json")["arms"]
    triples = read("triple-metric-summary.json")["arms"]
    occupation = read("occupation.json")
    arms = occupation["arms"]
    switches = read("contact_deadline/readings.json")["trials"]
    witness = read("triple-obstructions.json")[0]["certificate"]
    example = arms[0]["differingBranchExample"]
    frames = [
        frame("Release one, then two, then three",
              "Settle two stock-four Level 0 spheres. On each opening run the three funding doses separately, all at station 1.",
              "Station 1 and receiving observers on its routes",
              "Observer 0 ends its preparation at credit 131 or 136. Each receiving observer counts its own receipts.",
              "With at most two units, two accounting chains cover every payment. Giving each chain priority in turn produces the two null coordinates of a flat 1+1 chart.",
              ("First opening, entries at doses 1, 2, 3", [r["events"] for r in order[:3]]),
              ("Second opening", [r["events"] for r in order[3:]])),
        frame("Can the three-unit receipts still fit on a line?",
              "Match each ticket issue to its intake and follow the order in every local book. Select six actual receipts on the first opening.",
              "10, 4, 15, 9, 4 and 3 in witness order A–F",
              "Credits " + ", ".join(str(r[1]) for r in witness["receipts"]),
              "Each step holds one receipt fixed and moves its partner between comparable events. In flat 1+1 that must preserve the direction. The last pair reverses the first.",
              ("Forced pairs", "AB, AD, ED, EF, EC, BC, BA"),
              ("Receipts in second opening’s certificate", order[-1]["obstructionReceipts"])),
        frame("Can the extra signal reach the receiver in time?",
              "Reserve one of the five native bits, switch it at the selected source receipt and keep funding fixed. Compare all the working books with the switch off.",
              "Station 10 to 9 on 1879, and station 1 to 12 on 1901",
              "Compare the destination credit at the proposed deadline with its first actual marked receipt.",
              "On both histories the bit first appears after the disputed receipt. Every original contact and the other four bits are preserved. A channel faster than these paid routes would require an independent test.",
              ("Proposed destination credits", [r["disputedCredit"] for r in switches]),
              ("First marked destination credits", [r["firstMarkCredit"] for r in switches]),
              ("Original working entries", [r["endpointWords"] for r in switches])),
        frame("Give the clocks a plane",
              "Assign an integer event coordinate to every real issue and receipt. Place each station's intervening debit at a fitted fraction of a receipt interval.",
              "All participating stations on both three-unit exposures",
              "One unit of fitted proper time per local receipt interval",
              "Two spatial coordinates reproduce every recorded precedence and every unordered pair in both exposures. The line exclusion assumes that an unordered pair must be spacelike. A hidden signal opportunity would change that test.",
              ("Strictly spacelike pairs", [r["spacelikePairs"] for r in triples]),
              ("Complete local receipt intervals", [r["wholeClockTicks"] for r in triples])),
        frame("Forecast all the working doors",
              "Restart the same two openings and release four units together across 0, 1 and 8. Supply each station's last paid door and the registered service order.",
              "Every working station and collecting-door operators 32–37",
              "Each observed debit or receipt is scored at its own entry",
              "The number-field calculation predicts the outgoing side or incoming slot of every entry. The opposite first scheduling lane preserves the final outlet counts but changes some ordered records.",
              ("Door entries matched", sum(r["events"] for r in arms)),
              ("Entries changed with opposite first lane", [r["opcodeDisagreementsByFirstLane"]["1"] for r in arms]),
              ("Working receipts", sum(r["workingReceipts"] for r in arms))),
        frame("Keep the receipt when two intakes pay the same door",
              "Look up two services at 1 on the first four-unit exposure. Both start with no surplus before intake and select side 2.",
              "Station 1",
              f"Receipts {example['credits']}; local debit entries {example['firstDebitEntries']}",
              "The arrivals from 2 and 10 give the same outgoing occupation and a different intake record. Retaining the incoming slots gives a local isometry on the tested finite-sector construction.",
              ("Legal input basis states", occupation["basis"]["taggedBasis"]),
              ("Output signatures if the input receipt is erased", occupation["basis"]["erasingIncomingDoors"]),
              ("Largest indistinguishable class after erasure", occupation["basis"]["largestErasedClass"])),
        frame("Put the field in the same clocked geometry",
              "Carry an occupied ticket between its matched working endpoints and carry local stock with its station until the next payment.",
              "The same four returning sets of station books",
              "442 complete local receipt intervals across four independent exposures",
              "Every pair has the required causal relation in its exposure's 3+1 chart. The fitted paths and clock calibration leave the physical metric open. No phase or mass was supplied to the number predictor.",
              ("Recorded events", [r["recordedEvents"] for r in metrics]),
              ("Spatial coordinates in the supplied charts", [r["spatialCoordinates"] for r in metrics]),
              ("Timed local receipt intervals", sum(r["wholeClockTicks"] for r in metrics))),
    ]
    return dict(id="four-body-field", title="How many units can distinguish a line from a plane?",
                rows=["OW-04", "OW-21", "OW-30"],
                preparation="Two fully settled complete Level 0 openings. Vary single-donor funding from one to three and compare two held four-unit dose patterns on those openings.",
                scope="Exact finite causal-order and number-field comparisons. The positive charts fit clock rates and trajectories. Free species, boost symmetry, physical interference and dispersion are open.",
                frames=frames)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = cards()
    target = HERE / "replay.json"
    encoded = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.record:
        target.write_text(encoded)
    assert target.read_text() == encoded
    print(result["id"], len(result["frames"]), "frames")

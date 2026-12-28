"""Build the LDC frames from calibrated local prefixes and their held forecasts."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_text())


def frame(label, substrate, observer, clock, reading, *values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[dict(label=k, value=str(v)) for k,v in values])


def cards():
    bulk = read("bulk-readings.json")
    serial = read("local-readings.json")
    model = read("model_transfer/result.json")
    transfer = read("transfer-summary.json")
    binary, door = bulk["dose178"]
    reporters = read("reporters-readings.json")["prefixCodes"]
    pooled = next(r for r in reporters if r["roster"] == [0, 17])
    pair = binary["example"]["localReadings"]
    controls = serial["controls"]
    word = read("bulk-witness.json")
    frames = [
        frame("Remove the marks between probes",
              "On each enrolled Level 0 opening, release sixteen individually cleared units at 0. Every new entry gives one yes/no reading: did 0 pay through side 0 or 1?",
              "Observer 0 alone", "Its own book, read from the registered start",
              "One distinguishing prefix occurs while the entries are arriving for every preparation. No pulse number or end-of-train signal is given to the predictor.",
              ("Preparations resolved",controls["bit"]["uniqueOnArrival"]),
              ("Latest identifying entry",controls["bit"]["maximumEntriesIfResolved"]),
              ("Unresolved when reading only incoming doors", controls["receivedDoorOnly"]["unresolved"])),
        frame("Put the sixteen units in at once",
              "Keep the source and amount, and remove all intermediate appointments. Check the closing door response against the single-release calibration.",
              "Observer 0 and the six collecting doors", "Each station reads its own entries",
              "The same final paying sides give the same four-unit outlet forecasts. Observer 0 sees identical door and payload streams on some preparations with different later counts.",
              ("Enrolled preparations",bulk["profiles"]),("Diagnostic grant",16)),
        frame("Keep sixteen units and add a second notebook",
              "Give the single grant of sixteen at 0. Two named stations each stop on a recognizable local prefix and compare the resulting reports.",
              "Observers 0 and 17", "Each reads its own positive entries, starting at the registered opening",
              "Their joint reports identify every calibrated preparation and predict both four-unit doses. One station alone cannot do that at this dose. Delivery of the completed reports is supplied.",
              ("Maximum entries read at each site",pooled["caps"]),
              ("Distinct report pairs",pooled["jointReportPairs"]),
              ("Correct forecasts per later dose",pooled["correctPerDose"])),
        frame("Use the measured return period",
              "Calibration gives a period of 162 releases for the medium's next-door response. Supply one grant of 16+162 to 0 at the start.",
              "Observer 0 alone", "One bit on each real entry, paid or received",
              "The period-matched grant makes a longer local history while preserving the post-16 door response. Every run reaches the identifying entry while the pulse is still moving.",
              ("First sufficient fixed number of bits",binary["shortestFixedLocalPrefix"]),
              ("Shortest complete new book",binary["minimumAvailable"]),
              ("Entries if the local door is also read",door["shortestFixedLocalPrefix"])),
        frame("Read the 155th entry on the same contact",
              "On the second opening, compare two preparations with identical first 154 paid/received bits. The next matched entry involves Bea in both arms.",
              "Ada at station 0 and Bea at station 11",
              "Ada has received 55 payments since the opening in both arms",
              "Ada receives from Bea in one arm and pays Bea in the other. The packet label is identical. One local bit now selects different future outlet counts.",
              ("Absolute entries on Ada's two books",[r["signedLocalReading"]["version"] for r in word]),
              ("Local receipt clocks at that entry",[r["signedLocalReading"]["clock"]["credit"] for r in word]),
              ("Two four-unit forecasts for dose (2,1,1)", [r["measured"][0] for r in pair])),
        frame("Test both four-unit forecasts",
              "Let the large grant clear, then test each registered four-unit dose on the same closing bank. Compare the six actual collecting-door counts with the frozen forecast.",
              "Ada and collecting stations 32–37",
              "Ada recognizes her preparation before the later test is admitted",
              "The decoder uses the local binary prefix, the enrolled calibration and the future dose. After one extra grant at station 8 every altered preparation gives an unknown prefix. This original dictionary forecasts only on its enrolled menu.",
              ("Correct held outlet vectors",binary["correct"]),("Preparations",bulk["profiles"]),
              ("New preparations rejected after one extra grant at 8", transfer["totals"]["byMembershipAndForecast"]["outOfMenu/noMatch"])),
    ]
    frames.append(frame(
        "Predict how an unfamiliar preparation will read",
        "Allow the earlier single grant at 8 to be present or absent. Use only the original paying sides and the repair rule to calculate the possible source readings and both future dose outcomes.",
        "Observer 0 on the two original and two altered cohorts",
        "The last two candidates agree through 160 entries and 58 receipts. On entry 161 one receives and one pays.",
        "The model-calculated decoder forecasts the two outlet vectors from the observed bits on all 3,888 preparations. It needs the specified menu of possible interventions. No readout from an altered preparation was fitted.",
        ("Conflicting prefix classes at 155", model["first155ConflictingClasses"]),
        ("Longest local read", model["minimumSufficientWorstCaseEntries"]),
        ("Correct native outlet vectors", model["independentlyCheckedObserverForecasts"])))
    return dict(id="unmarked-observer",title="Can Ada forecast the outlets from one unfinished pulse?",
                rows=["OW-04","OW-30"],
                preparation="Whole stock-four Level 0 openings 1879 and 1901. Compare sixteen separate grants, one grant of sixteen and one period-matched grant of 178.",
                scope="Forecasts the six collecting-door occupations on the enrolled preparations. The return period counts source grants. Physical clock frequency, particle identity and dispersion remain open.",
                frames=frames)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",action="store_true")
    args = parser.parse_args()
    data = cards()
    text = json.dumps(data,ensure_ascii=False,indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    print(data["id"],len(data["frames"]),"frames")

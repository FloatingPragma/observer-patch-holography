"""Build the viewer cards from the witnesses' threshold receipts."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def interval(bounds):
    return " to ".join(f"{value:g}" for value in bounds).replace("-", "−")


def metrics(rows):
    return [{"label": label, "value": str(value)} for label, value in rows]


def deck():
    result = runpy.run_path(str(HERE / "read.py"))["check"]()
    assert result == json.loads((HERE / "readings.json").read_bytes())
    axis = result["axes"]
    lead_checks = result["remoteLeadChecks"]
    frames = [
        {
            "label": "Finance and check the two incoming leads",
            "substrate": "U pays P, which can then forward one signal to receiver R. A second neighbour W pays the reference. Blocking U removes the forwarded signal.",
            "observer": "R is 32676893. W is 32676868. On each threshold test W reads one payment from R and one from a marker. Their order reports the result.",
            "clock": "R receives one payment per credit over 34 credits. The signal enters on credit 7. First test a single reference on credit 8 or 11 on the same target.",
            "reading": "The two timings give opposite interference signs, as predicted by the earlier phase calibration at observer 2603. At fixed signal timing the three original target signs give identical receiver words.",
            "values": metrics(
                [
                    ("One-credit reference contrast", interval(lead_checks["one8"])),
                    ("Four-credit reference contrast", interval(lead_checks["one11"])),
                    ("Shutter exposures", result["exposures"]),
                    ("Paid threshold reports", result["paidThresholdReports"]),
                ]
            ),
        }
    ]
    for positive, negative, title, reading in (
        (
            "plus",
            "minus",
            "Measure the projected spatial axes",
            "The real ratios admit +φ and −φ for the two six-pulse trains. Both trains retain a small, resolved imaginary component. These are supplied reference settings.",
        ),
        (
            "smallPlus",
            "smallMinus",
            "Resolve the smaller candidate colour axes",
            "The receiver separates the two signs and the smaller amplitude scale. The negative train misses the exact target −0.618034. The port turn acting on a physical product remains to be measured.",
        ),
    ):
        frames.append(
            {
                "label": title,
                "substrate": "Send six equal reference payments on the registered times for each setting. On independent copies open the target and reference leads separately, together or neither.",
                "observer": "W reads the target-only, reference-only, blank and combined thresholds. The contrast is combined plus blank power minus both single powers.",
                "clock": "Compare the contrasts with the actual target-financed arrival at R credit 7 or 10, using the earlier clock rotation to extract both components.",
                "reading": reading,
                "values": metrics(
                    [
                        (
                            "Positive train, real ratio",
                            interval(axis[positive]["realRatio"]),
                        ),
                        (
                            "Positive train, imaginary ratio",
                            interval(axis[positive]["imagRatio"]),
                        ),
                        (
                            "Negative train, real ratio",
                            interval(axis[negative]["realRatio"]),
                        ),
                        (
                            "Negative train, imaginary ratio",
                            interval(axis[negative]["imagRatio"]),
                        ),
                    ]
                ),
            }
        )
    frames.append(
        {
            "label": "Predict the held signal and split the leads",
            "substrate": "Move P’s actual payment to credit 9. Apply two pickup configurations to the same incoming history. The second keeps interference within W’s train and adds P’s power separately.",
            "observer": "W’s single-lead threshold reports agree in both configurations for every train. With both leads open the common-mode contrasts follow the two-projection forecasts.",
            "clock": "Use only R credits 7 and 10 to predict the contrast at credit 9. Compare the held results across both orderings and enclosing collars.",
            "reading": "Both candidate colour-axis programs have a held signal well above the separate-mode resolution. The single-mode response and timings were supplied. No joint colour probability has been measured.",
            "values": metrics(
                [
                    (
                        "Positive small train, forecast",
                        interval(axis["smallPlus"]["predictedAt9"]),
                    ),
                    (
                        "Positive small train, held",
                        interval(axis["smallPlus"]["observedAt9"]),
                    ),
                    (
                        "Negative small train, held",
                        interval(axis["smallMinus"]["observedAt9"]),
                    ),
                    (
                        "Split-lead control on all four trains",
                        interval(axis["smallPlus"]["splitContrastAt9"]),
                    ),
                ]
            ),
        }
    )
    return {
        "id": "colour-phase",
        "rows": ["OW-12", "OW-13"],
        "title": "Can one receiver measure the sign of a projected colour axis?",
        "preparation": "On bounded Level 202 an independently assayed target funds one actual signal. A separate neighbour supplies timed reference pulses to the same receiver.",
        "scope": "Two optical projections predict a third reading. The detector resolves both proposed relative signs and sizes in supplied trains. Coupling those turns to retained colour remains open.",
        "frames": frames,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    output = HERE / "replay.json"
    if args.record:
        output.write_text(raw)
    assert output.read_text() == raw
    print("Four colour-phase frames match the checked paid thresholds.")

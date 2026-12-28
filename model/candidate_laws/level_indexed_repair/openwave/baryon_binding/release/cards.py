"""Export the release, shutter control and chronology-independent distance bound."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def values(*pairs):
    return [{"label": label, "value": str(value)} for label, value in pairs]


def deck():
    result = runpy.run_path(str(HERE / "read.py"))["check"]()
    assert result == json.loads((HERE / "readings.json").read_bytes())
    rival = runpy.run_path(str(HERE / "control.py"))["control"]
    rows = result["settings"]
    all_open = rows[-1]
    return {
        "id": "baryon-release",
        "rows": ["OW-13"],
        "title": "Can three deposits travel as one bound object?",
        "preparation": "Three neighbours give 5 one ordinary payment each. Then all stations are released without added funding on the measured whole Level 0 sphere. Three disjoint ordinary guides lead to 4.",
        "scope": "Both junctions can pay three tasks, yet a pair must spread to four graph contacts in transit. Identifying the valence flavours and a subthreshold physical nucleon remains open.",
        "frames": [
            {
                "label": "Pay three tasks at two junctions",
                "substrate": "Fund 0, 16 and 8 to pay 5. Release all stations and follow the three branches to 4. Run the work challenges on independent copies of each cut.",
                "observer": "Observer 5 receives three preparation payments. At 4, the three terminal branch neighbours supply the first three entries.",
                "clock": "5 and 4 each read their own first three incoming credits. Their clocks need no common origin or rate.",
                "reading": "Both cuts can buy three tasks. Once 4 spends them freely, the three excess units ultimately reach collectors.",
                "values": values(
                    (
                        "Payable at 5 and then at 4",
                        f"{all_open['firstPayableAt5']}, {all_open['payableAt4']}",
                    ),
                    ("Incoming payers at 4", all_open["firstPayersAt4"]),
                    ("Transfers to reunion", all_open["transfersToArrival"]),
                    ("Further transfers to final clearance", all_open["laterPayments"]),
                ),
            },
            {
                "label": "Close each branch separately",
                "substrate": "Set any subset of the three second relays to vacancy before the shots. Each closed relay receives and retains the incoming unit. Keep the original source and release protocol.",
                "observer": "Observers 3, 19 and 25 see the branch passages. Observer 4 records exactly which terminal neighbours reached it.",
                "clock": "Reconstruct each branch’s own ordered payments. Allow every relative path ordering and any simultaneous independent advances.",
                "reading": "Closing one branch removes exactly one arrival. With all branches open, every ordering includes a pair at least four working contacts apart.",
                "values": values(
                    (
                        "Received for zero, one, two and three open paths",
                        [rows[i]["payableAt4"] for i in (0, 1, 3, 7)],
                    ),
                    ("Position triples checked", result["positionTriples"]),
                    (
                        "Least attainable maximum pair distance",
                        result["smallestMaximumDiameter"],
                    ),
                ),
            },
            {
                "label": "Check what a binding detector would need",
                "substrate": "Compare two finite release models with compact energy 1, isolated separated energies 6 and identical compact-to-separated coupling. Change the mutual coupling of the two separated states from zero to −5.",
                "observer": "A constituent-resolved detector checks separation at a chosen later clock reading. A separate coherent channel probe measures the coupling that differs.",
                "clock": "These two controlled Hamiltonians give a check on the finite theorem. An independently calibrated free generator is still required for the native nucleon test.",
                "reading": "Diagonal energies alone give the same forecast for incompatible releases. Bounds on all channel couplings and the released energy band can certify persistence at each later reading.",
                "values": values(
                    (
                        "Maximum separated probability, independent channels",
                        rival(Fraction(0)),
                    ),
                    (
                        "Maximum separated probability, mixed channels",
                        rival(Fraction(-5)),
                    ),
                    ("Native release/shutter arms including blanks", result["arms"]),
                ),
            },
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Three OW-13 replay frames agree with both release records and the exact spectral control."
    )

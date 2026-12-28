"""Build the fixed-sites replay from the verified paid-contact counts."""

import argparse
import gzip
import json
from pathlib import Path
import runpy
import sys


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


def counted_frame(trial, wording, interpretation):
    dose = trial["sourceDose"]
    return frame(
        wording,
        f"On four fresh copies, give {dose} or {dose + 1} grants to 22. At each dose, leave probe 26 empty or give it one grant. Run each copy to clearance.",
        "Receiver 18 counts only payments from 17, on complete Level 0 opening 6200.",
        f"Receiver 18 starts at credit {trial['fromCredit']}; its four closing credits are "
        + ", ".join(map(str, trial["toCredits"]))
        + ".",
        interpretation,
        [
            (
                "Receipts · lower dose without / with probe, then higher dose without / with probe",
                trial["addressedReceipts"],
            ),
            ("Counts added by the probe at the two doses", trial["probeMarginals"]),
            ("Change in the probe’s contribution", trial["interaction"]),
            (
                "Pool of ternary readings in the same four runs",
                trial["ternaryReadings"],
            ),
        ],
    )


def fourth_flight(books, expected_path):
    trial = books["trials"]["46"]
    local = {}
    for station, doors in enumerate(books["doors"]):
        earlier = [books["cold"], trial["source"], *trial["probes"][:3]]
        ops = [
            word % 8 for window in earlier for word in bytes.fromhex(window[station])
        ]
        issued = [ops.count(side) for side in range(3)]
        local[station] = dict(
            credit=len(ops) - sum(issued),
            debit=sum(issued),
            sent=issued,
            near=doors,
            priority=books["priority"][station],
            words=trial["probes"][3][station],
        )
    tickets = runpy.run_path(str(HERE.parents[5] / "observer_trials/tickets.py"))
    flight = tickets["follow"](dict(local=local, grants=[26]), len(local), 26)
    assert flight["end"] == "collection"
    payments = []
    for leg in flight["route"]:
        issue, receipt = leg["issue"], leg["receipt"]
        sender, door, ordinal = issue["ticket"]
        payments.append(
            {
                "from": sender,
                "to": issue["peer"],
                "door": door,
                "ordinal": ordinal,
                "sendEntry": issue["version"],
                "sendCredit": issue["credit"],
                "receiveEntry": receipt["version"] if receipt else None,
                "receiveCredit": receipt["credit"] if receipt else None,
            }
        )
    assert bytes(3 * item["from"] + item["door"] for item in payments) == expected_path
    return payments


def flight_readings():
    paths = HERE / "paths"
    sys.path.insert(0, str(paths))
    reader = runpy.run_path(str(paths / "check.py"))
    books = json.loads(gzip.decompress((paths / "books.json.gz").read_bytes()))[
        "6200/standard"
    ]
    result = reader["verify_opening"](books, True)
    assert json.dumps(result, sort_keys=True) == json.dumps(
        json.loads((paths / "readings.json").read_text())["6200/standard"],
        sort_keys=True,
    )
    traces = [
        [
            reader["measured_path"](words, books["doors"], books["priority"])
            for words in books["trials"][dose]["probes"]
        ]
        for dose in ("46", "47")
    ]
    left, right = traces
    assert left[:3] == right[:3] and left[3][:28] == right[3][:28]
    choices = [path[3][28] for path in traces]
    assert all(choice // 3 == 22 for choice in choices)
    payees = [books["doors"][22][choice % 3] for choice in choices]
    assert payees == [35, 13]
    signs = [
        result["native"][dose]["decoded"]["8"]["possibleSigns"] for dose in ("46", "47")
    ]
    assert signs == [[-1], [1]]
    return frame(
        "Send a series of independent probes from 26",
        "On separate copies, hide a cleared source dose of 46 or 47 grants at 22. Launch eight probe units one at a time from 26 on each bank, collecting each before the next. Withhold the source books and absolute clocks from the decoder.",
        "Station 22 and its payees 35 and 13, with the flight tickets pooled along each route.",
        "The first three flights agree payment for payment. On the fourth, station 22 records a different issue on the 29th matched leg.",
        "Station 22 pays 35 in one preparation and 13 in the other. Matching the eight paths against the calibrated dose menu identifies one sign in each preparation. The source-only assay confirms both signs.",
        [
            ("Payments on the three identical paths", list(map(len, left[:3]))),
            (
                "Fourth flight · payments in the two preparations",
                [len(left[3]), len(right[3])],
            ),
            ("Source signs identified", [sign[0] for sign in signs]),
        ],
    ), fourth_flight(books, left[3])


def blind_frame():
    folder = HERE / "blind_meter"
    name = "6251/standard"
    reader = runpy.run_path(str(folder / "check.py"))
    predictions = reader["blind"](reader["load"]("books.json.gz"), True)
    archived = json.loads((folder / "readings.json").read_text())["allSites"][
        "preparations"
    ]
    assert predictions == archived
    parity = runpy.run_path(str(folder / "signed_parity.py"))["score"]()
    assert (
        json.dumps(parity, indent=2) + "\n"
        == (folder / "signed-parity.json").read_text()
    )
    controls = parity["controls"][name]
    keys = reader["load"]("sealed.json.gz")[name]["trials"]
    trials = {
        tuple(sorted(key["grants"].items())): trial
        for key, trial in zip(keys, predictions[name]["trials"], strict=True)
    }
    one, two = (trials[((station, dose),)] for station, dose in (("22", 1), ("28", 2)))
    assert one["sign"] == two["sign"] == -1
    assert one["probes"] == [5, 5] and two["probes"] == [4, 6]
    assert (
        controls["blank"]["residueModSix"]
        == controls["oneAtBoth"]["residueModSix"]
        == 0
    )
    return frame(
        "Read a hidden preparation without a dose menu",
        "Keep one bank running on opening 6251. Before and after each hidden source program, launch probes at 26 until all 38 stations have issued. Each reporter supplies its last outgoing side before the program and its first after it.",
        "The 38 local reporters, pooling their signed and parity readings on the standard priority.",
        "The one-at-22 trial takes five probe flights before and five after. The two-at-28 trial takes four before and six after. These counts delimit the local issue records.",
        "The signed ternary reading is −1 on both trials. Adding parity separates them. A single grant at both stations agrees with the blank in the selected modulo-six channel, but the full ten-bit word distinguishes them.",
        [
            (
                "Modulo-six reading · one at 22 / two at 28",
                [controls[key]["residueModSix"] for key in ("oneAt22", "twoAt28")],
            ),
            (
                "Full parity word as an integer · joint / blank",
                [controls[key]["parityWord"] for key in ("oneAtBoth", "blank")],
            ),
            (
                "Ternary reporters missing with one flight on each side · one at 22 / two at 28",
                [len(one["shortMissing"]), len(two["shortMissing"])],
            ),
        ],
    )


def count_frame():
    folder = HERE / "blind_meter/donors/pair"
    reader = runpy.run_path(str(folder / "read.py"))
    public = json.loads(gzip.decompress((folder / "books.json.gz").read_bytes()))
    sealed = json.loads(gzip.decompress((folder / "sealed.json.gz").read_bytes()))
    readings = reader["scan"](public)
    reader["audit"](public, sealed, readings)
    assert (
        json.dumps(readings, sort_keys=True, indent=2) + "\n"
        == (folder / "readings.json").read_text()
    )
    first = readings["standard"]["comparisons"]["AC"]["first"]
    assert first == readings["reversed"]["comparisons"]["AC"]["first"]
    assert first["probe"] == first["hop"] == 1 and first["payer"] == 26
    assert [branch["payee"] for branch in first["branches"]] == [37, 17]
    assert [branch["payeeProbeCredit"] for branch in first["branches"]] == [1, 1]
    assert all(
        row["everyPair"]["distinctSignaturesThroughTwo"] == 780
        for row in readings.values()
    )
    cut = frame(
        "Count hidden source grants on a fresh opening",
        "From the same settled cut of opening 6253, supply one grant at 33, one each at 35 and 37, or none. Release a probe at 26 and repeat under both receiving priorities.",
        "Station 26 reports its issue, and the first payee, 37 or 17, confirms the receipt.",
        "The first issue occurs at 26’s probe credit 0 in both arms. Each payee confirms at its own first probe receipt.",
        "The first probe follows different doors after the single and double grants. Separately, finite addition of ten binary and eight ternary readings distinguishes all 780 zero-, one- and two-grant programs on this roster. The native comparison tests three arms. It establishes a funded source count; identifying neutral decay products remains open.",
        [
            (
                "First payee · one at 33 / one each at 35 and 37",
                [branch["payee"] for branch in first["branches"]],
            ),
            ("First-flight lengths in payments", first["flightLengths"]),
            ("Distinct signatures in the finite enumeration", 780),
        ],
    )
    cut["evidence"] = "blind_meter/donors/pair/README.md"
    return cut


def replay():
    result = runpy.run_path(str(HERE / "check.py"))["verify"]()
    assert json.dumps(result, indent=2) + "\n" == (HERE / "readings.json").read_text()
    summary = result["summary"]
    pair = result["preparations"]["6200/standard"]["addressed"]["17->18"]["sameTernary"]
    assert [(r["sourceDose"], r["interaction"]) for r in pair] == [(2, -1), (5, 1)]
    assert pair[0]["ternaryReadings"] == pair[1]["ternaryReadings"]
    assert summary["preparationsWithAMatchedReversal"] == {"17->18": 20, "0->11": 20}
    assert summary["directedContactsWithCommonNonzeroCoefficient"] == {}
    assert all(
        row["workingDoorsWithBothSigns"] == 108
        for row in result["preparations"].values()
    )
    frames = [
        counted_frame(
            pair[0],
            "At two source grants, measure what the probe adds",
            "At two grants the probe adds one incoming payment to 18. At three it adds none. The extra source grant lowers the probe’s contribution by one.",
        ),
        counted_frame(
            pair[1],
            "Keep the stations and ternary readings fixed",
            "At five grants the probe adds nothing. At six it adds one. All four ternary readings repeat the earlier values, yet the same increase in source funding now raises the probe’s contribution by one.",
        ),
        frame(
            "Repeat at a second receiver and on held openings",
            "Repeat the four-arm comparisons at receiver 18 and at receiver 11. Keep the source at 22 and the probe at 26 on all ten settled openings, under both receiving priorities.",
            "Receiver 18 listens to 17; receiver 11 listens to 0.",
            "Each receiver counts addressed arrivals between its own opening and closing credits.",
            "Both fixed contacts show reversals with matched ternary readings in all 20 settings. Over a predicted 2,160-grant cycle, changes in the probe’s contribution take both signs at every working contact. The native clearances test selected doses.",
            [
                ("Openings × priorities", "10 × 2"),
                ("Working contacts", summary["workingContacts"]),
                ("Native clearances", summary["totalClearances"]),
                ("Contacts with one common nonzero sign-product coefficient", 0),
            ],
        ),
    ]
    path_frame, payments = flight_readings()
    frames.append(path_frame)
    frames.append(blind_frame())
    frames.append(count_frame())
    return dict(
        id="fixed-sites",
        title="Can one more source grant reverse a probe reading at fixed stations?",
        rows=["OW-01", "OW-09", "OW-20"],
        preparation="On complete Level 0, settle the 38 working stations. Change the number of grants at source 22, release a separate grant at probe 26 and compare matched clearances with the probe withheld.",
        scope="The observable is the number of addressed receipts. The pooled ternary inventory does not determine the sign of this interaction. Electric charge of isolated matter, work in energy units and a Coulomb law at measured range remain open.",
        frames=frames,
        payments=payments,
        paymentsLabel="Opening 6200, 46 hidden source grants. Follow the fourth probe from 26 to collection. Each endpoint’s entry and credit include its own earlier history; the blinded sign test compares only directions.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions to check the tickets")
    result = replay()
    raw = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    output = HERE / "replay.json"
    if args.record:
        output.write_text(raw)
    if raw != output.read_text():
        raise SystemExit("The fixed-sites replay differs from its observer records")
    print(
        f"{len(result['frames'])} fixed-sites Collider frames match the observer records."
    )

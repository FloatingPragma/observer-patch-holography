"""Build the Collider reading sequence from the checked station comparisons."""

import argparse
import json

from read import HERE, data


def frame(label, substrate, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def cards():
    report = json.loads((HERE / "readings.json").read_text())
    charts = json.loads((HERE / "chart.json").read_text())
    flight = json.loads((HERE / "flight.json").read_text())["comparisons"][0]
    arms = data(HERE / "switches.json.gz")
    probe = json.loads((HERE / "probes.json").read_text())["exposures"]
    donors = json.loads((HERE / "source-controls.json").read_text())["comparisons"]
    totals = report["countByAttribution"]
    left, right = report["calibratedCharts"]
    control = report["equalDoseControl"]
    frames = [
        frame(
            "Who paid the extra count?",
            "On each of two settled spheres release three units at 0, 1 and 8. Repeat with one additional unit at each working station in turn.",
            "The 38 payers and their collecting-door operators",
            "Each station compares successive issues through the same door against its closed three-unit book.",
            "Exactly one extra count appears each time. The complete books distinguish three possible answers to whether the added unit paid it.",
            ("Must have paid", totals["forced"]),
            ("Could have paid", totals["possible"]),
            ("Could never have paid", totals["excluded"]),
        ),
        frame(
            "Follow the unit from station 8",
            "Open two four-unit exposures. At 0 and 1 start with two units and one, then one and two. Both times add the fourth at 8.",
            "Station 8 and collectors 32, 36 and 37",
            "37 reads the original unit at credit 66. The extra collector count is read at credit 67 on that collector’s own clock.",
            "Every possible origin assignment sends the original unit to 37. Changing the background moves the extra count from 36 to 32. Its contributing payments form a single ordered chain.",
            (
                "Original routes in transfers",
                [c["actualFundingPath"]["issues"] for c in charts],
            ),
            (
                "Additional routes in transfers",
                [left["additionalPayments"], right["additionalPayments"]],
            ),
        ),
        frame(
            "Send a message after the unit leaves",
            "On the source’s first debit set one reserved record bit. At this point the station has already paid its last spendable unit.",
            "Station 8 and the operators at its two possible extra exits",
            "Station 8, entry 240, credit 118. Its next receipt has yet to arrive.",
            "The station still holds the one-unit difference against the calibrated books. Its late message appears on every subsequent payment of that difference and reaches the extra exit.",
            ("Spendable units at the switch", arms[0]["sourceCut"]["spendable"]),
            (
                "Receiving stations",
                [left["additionalExit"][0], right["additionalExit"][0]],
            ),
        ),
        frame(
            "Turn either message on or off",
            "Choose an independent early bit before launch, run all four combinations, then exchange the bit assignments on each opening.",
            "37 reads the early choice. The extra collector reads the late choice.",
            "Read the payload on the terminal debit of each route, at entry 135 or 137 of the respective book.",
            "The two readings recover both choices independently. The early report follows every payment funded by 8. The late report arrives at the extra collector and is absent from the original’s terminal ticket.",
            ("Native arms", len(arms)),
            (
                "Recovered choices",
                sorted(
                    {
                        (
                            int(bool(a["bodyPayload"] & a["earlyBit"])),
                            int(bool(a["wavePayload"] & a["lateBit"])),
                        )
                        for a in arms
                    }
                ),
            ),
        ),
        frame(
            "Read the doors after collection",
            "When all four units have been collected, give one new plain unit to a single station. Repeat independently for every station and its three-unit reference.",
            "7 with receivers 8 and 20, and 37 with receiver 26",
            "Both times 20 reads the changed probe at entry 196, credit 97. The probe from 37 still pays 26.",
            "The original from 8 never visited 7, yet 7 now sends its probe to 20. The original paid twice at 37 and that probe keeps its reference direction. Across all comparisons the remaining door rotations follow the chain of extra payments.",
            (
                "Directions predicted by extra current",
                sum(r["summary"]["correctCurrent"] for r in probe),
            ),
            (
                "Directions predicted by actual funding",
                sum(r["summary"]["correctFunding"] for r in probe),
            ),
            ("Station comparisons", sum(r["summary"]["checked"] for r in probe)),
        ),
        frame(
            "Identify the earlier donor",
            "Conceal the grant and the preceding flight. Test 38 possible donors and a blank on each background by running the native repairs to collection.",
            "7 sends one ordinary probe, and its neighbour checks the receipt",
            "In the donor-8 trial, 7 pays 20 at its own credit 116. Only the first direction matters to the identification.",
            "Side 1 singles out the earlier grant at 8 on both preparations. Other sides leave several donors possible. With the calibrated reference directions, this one reading identifies which 21- or 11-payment route occurred.",
            ("Native alternatives tested", sum(len(r["arms"]) for r in donors)),
            (
                "Donors yielding side 1 on each preparation",
                [r["byObservedSide"][1] for r in donors],
            ),
        ),
        frame(
            "Repeat while a flight is under way",
            "On the bounded Level 202 preparation leave the first unit at 49 and add one at 72 after their shared contact.",
            "72, 49, and collectors 6316 and 2683",
            "At 72 the extra grant is spent at credit 1740. The first debit above the reference quota is at credit 1742. The new outlet reads credit 449.",
            "Every allowed assignment sends the new unit to the old outlet. The original unit pays the additional terminal ticket at 2683.",
            ("Reference transfers", flight["baselineTransfers"]),
            ("Joint transfers", flight["jointTransfers"]),
            ("Transfers on the additional chain", flight["causalExcessTransfers"]),
        ),
        frame(
            "Move a grant while holding the total fixed",
            "Compare the two four-unit exposures directly. Move one initial background unit from station 0 to station 1.",
            "All four collecting-door operators",
            "Match the terminal tickets by payer, side and absolute side ordinal.",
            "32 gains a count and 36 loses one. The full set of collecting books distinguishes this redistribution from adding a unit. A mass or phase measurement would have to identify which chain its instrument follows.",
            ("Gained ticket", control["gained"]),
            ("Lost ticket", control["lost"]),
            ("Net added", control["netCount"]),
        ),
    ]
    return dict(
        id="collective-current",
        title="Which particle paid the extra count?",
        rows=["OW-04", "OW-30"],
        preparation="Two complete stock-four Level 0 openings and five bounded Level 202 flight comparisons. All tracked transfers use ordinary level-indexed repair.",
        scope="One conserved collective excitation relative to a calibrated background. Switched payloads are supplied interventions. Species, coherent phase and free dispersion remain open.",
        frames=frames,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    deck = cards()
    raw = json.dumps(deck, indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if opts.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(deck["id"], len(deck["frames"]), "frames")

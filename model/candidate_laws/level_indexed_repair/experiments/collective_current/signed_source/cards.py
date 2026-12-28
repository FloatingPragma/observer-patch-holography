"""Build and verify the source-displacement cards directly from the outlet books."""

import argparse
import json
from pathlib import Path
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
    return dict(
        id="signed-source",
        title="Do extra and missing grants turn equally far?",
        rows=["OW-01", "OW-20"],
        preparation="Whole Level 0, seed 1901. Shift one of three simultaneous background grants from 0 to 1. Withhold or double the nominal unit at 8 and read all six collectors.",
        scope="A held test of opposite signed outlet responses and an independent opening. Mapping this detector to electric charge and to a physical force remains open.",
        frames=frames,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    raw = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    p = HERE / "replay.json"
    if args.record:
        p.write_text(raw)
    assert raw == p.read_text()
    print(
        "Checked seven signed-source cards against the donor-8 and all-donor native records."
    )

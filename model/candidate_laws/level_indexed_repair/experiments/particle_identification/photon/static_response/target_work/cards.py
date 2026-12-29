"""Rebuild the saved-work replay from paid receiver assays."""
import argparse
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def value(label, entry):
    return {"label": label, "value": str(entry)}


def build():
    means, samples = run_path(str(HERE / "read.py"))["audit"]()
    pair = means[(0, 3), 1]
    triple = means[(0, 1, 5), 3]
    return {
        "id": "receiver-work",
        "title": "Can single receivers predict which of three will collect?",
        "rows": ["OW-20", "OW-23", "OW-29"],
        "preparation": "On a six-station ring, a vacant receiver can catch one free release. After clearance it attempts its own next paid task on a copy. Compare its cost with the same receiver’s dark trial.",
        "scope": "The measured unit is the grant saved on one job. Identifying an electric source, a physical range or the speed of a propagating excitation requires independent measurements.",
        "frames": [
            {
                "label": "Price a single catch",
                "substrate": "Compare a dark receiver, a direct deposit, and a launch from another station. Count the grants needed to fund the receiver’s job after each free flight.",
                "observer": "For a launch at station 33360896 the single receiver at 32670721 saves one grant on two of its eighteen launches. Each paid task has matching records at its two ends.",
                "clock": "Restore stocks after each launch and retain the doors left by the science payments. Stop when that opening recurs.",
                "reading": "One captured release saves one grant on the actual job. An intact receiver visited by the same source has a different visit fraction when each instrument prepares its own next opening.",
                "values": [value("Grant saving per launch at 32670721", means[(0,), 3][0]),
                           value("Intact first-visit fraction", "5/51"),
                           value("Single-receiver cycle, launches", samples[(0,), 3])],
            },
            {
                "label": "Open competing receivers",
                "substrate": "Measure one open receiver at a time for all six sources. Predict all 15 two-receiver settings and the held three-receiver setting by balancing the measured payments.",
                "observer": "For a launch at 33360896, receiver 32670721 saves nothing when 33358336 and 32676864 also open. Each of the latter two saves one grant in seven launches.",
                "clock": "Each receiver prices the same cleared science shot on its own copy. The payee’s receipt checks the completed job.",
                "reading": "The single-receiver measurements predict every held panel. Applying each solo price independently fails on every panel. Stopping a flight changes the doors carried into the next launch.",
                "values": [value("Held receiver panels predicted", "96 of 96"),
                           value("Source 1, receivers 0 and 3", ", ".join(map(str, pair))),
                           value("Source 3, receivers 0, 1 and 5", ", ".join(map(str, triple)))],
            },
            {
                "label": "Match the opening before comparing instruments",
                "substrate": "On selected identical openings, insert a vacancy on one copy. Compare its paid capture with the first visit on the intact copy.",
                "observer": "The paths match up to the catcher on all 180 comparisons. With each detector running its own continuing cycle, passive visits and active savings differ for all 30 distinct source–receiver pairs.",
                "clock": "Compare ordered bilateral tickets through the first arrival, then full-cycle readings in the separate continuing runs.",
                "reading": "A fixed correction per source or receiver cannot turn passive readings into reciprocal work prices. The directed product around a triangle cancels all such corrections.",
                "values": [value("Reciprocal triangle checks, work", "20 of 20"),
                           value("Reciprocal triangle checks, passive visits", "3 of 20")],
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the source records.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Regenerate replay.json.")
    args = parser.parse_args()
    result = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.write:
        path.write_text(result)
    elif path.read_text() != result:
        raise SystemExit("The archived replay differs from the verified result.")

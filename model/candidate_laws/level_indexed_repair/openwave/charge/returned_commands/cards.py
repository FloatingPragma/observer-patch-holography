"""Build the paired-order and three-mode replay from the checked references."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, *pairs):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in pairs],
    )


def deck():
    native = runpy.run_path(str(HERE / "read.py"))["check"]()
    bound = runpy.run_path(str(HERE / "controls.py"))["check"]()
    credit, payer_a, payer_b = native["witness"]
    return dict(
        id="returned-charge-commands",
        rows=["OW-01", "OW-12"],
        title="Which order reached the charged-product detector?",
        preparation="Prepare each of six isolated catches with one grant from parent 33363969. Keep the target and ring working; let exterior stations retain their receipts. Pay a common commissioning pass.",
        scope="The runs establish work, source-off controls and local order. A separate theorem predicts which coherent visibility would certify three modes; that phase was not acquired.",
        frames=[
            frame(
                "Two repeatable purchases",
                "Command A admits nine grants at four ring stations, one flight at a time. B reverses the admission order. Neither funds the product directly.",
                "The target makes three outgoing payments on each command and records three receipts from its ring neighbour.",
                "On each separate bid copy the target buys its next job for one extra grant after the working hands return.",
                "The nine grants give 33 physical transfers and restore every working holding and door. Exterior receipts remain funded.",
                ("Grants per command", 9),
                ("Transfers per command", 33),
            ),
            frame(
                "Read the order away from the source",
                "On the 33360903 preparation run AB or BA after the same common pass.",
                f"Observer 33358336 records payer {payer_a} on AB and {payer_b} on BA. It receives no source grant during either command.",
                f"The distinguishing receipt is number {credit} on 33358336’s own clock.",
                "All six target neighbours distinguish AB from BA. Each target's own receipt and issue words are identical across the two orders.",
                (
                    "Distinct neighbour orders",
                    native["centres"]["different_neighbour_order"],
                ),
                ("Identical target orders", native["centres"]["same_target_order"]),
            ),
            frame(
                "Repeat with the original source off",
                "Start the same guides with each catcher vacant and omit the parent's single science grant. Run the common commissioning pass.",
                "All six targets go from two grants for their first job to one. One pass can prepare a deposit without the original source.",
                "After commissioning count B's events from the start of the command. The original clocks retain their history.",
                "Five blank targets also reproduce the caught target’s entire B word. A paid return cannot by itself identify an internal response of the product.",
                ("Blank prices before / after", "2 / 1"),
                ("Matching blank B words", native["centres"]["blank_matches_target_B"]),
            ),
            frame(
                "Held coherent test",
                "On one product, compare a qualified unitary command with a matched bypass after one or three uses. Both arms require common reference and loss calibration.",
                "For a one-command visibility magnitude at most 0.2, any two occupied eigenphases give a three-command magnitude at most 0.568.",
                "Hold enrollment and the repeated command fixed. Keep timing and previous order records from revealing the compared arm.",
                "A lower limit above 0.568 would certify at least three coherent eigenphases. The experiment measured paid records; qualifying the participating colour or electric action remains open.",
                ("One-command upper bound", "1/5"),
                ("Two-mode held upper bound", bound),
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    arg = parser.parse_args()
    assert __debug__
    data = json.dumps(deck(), indent=2, ensure_ascii=False) + "\n"
    path = HERE / "replay.json"
    if arg.record:
        path.write_text(data)
    assert data == path.read_text()
    print("Four frames agree with the paid and mathematical controls.")

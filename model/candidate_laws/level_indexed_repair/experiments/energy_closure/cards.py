"""Build the recorded comparisons for the work and radial-current instruments."""

import argparse
from decimal import Decimal, ROUND_FLOOR, ROUND_CEILING
import json
from pathlib import Path
from check import inspect

HERE = Path(__file__).resolve().parent


def interval(bounds, places=3):
    step = Decimal(1).scaleb(-places)
    a, b = (Decimal(str(x)) for x in bounds)
    return f"{a.quantize(step, rounding=ROUND_FLOOR)} to {b.quantize(step, rounding=ROUND_CEILING)}"


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def cards():
    d = inspect(json.loads((HERE / "books.json").read_bytes()))
    orig = d["arms"]["original"]
    alt = d["arms"]["alternating"]
    f = d["forecast"]
    assert min(f["predictedCurrentRatio"]) < 0
    return dict(
        id="energy-closure",
        title="Can two work readings predict which way the wave moves?",
        rows=["OW-02", "OW-03", "OW-30"],
        preparation="Use the original charged radial chamber on the six-station bounded Level 202 circuit. Repeat the same bound-mode preparation for each grating pulse, signed energy reading and radial population reading.",
        scope="The transport is native. The prepared radial mode, kinetic operator, probability meter and its dwell and phase reference are supplied. The trials compare work and transport on that mode. The free unit’s rest energy, clock and dispersion remain open.",
        frames=[
            frame(
                "Calibrate with two earlier kicks",
                "Ada and Bea use their archived signed work readings at grating settings 8 and 16.",
                "Ada at 0 and Bea at 5",
                "Earlier complete reports by Ada credit 54,973 and Bea credit 110,298",
                "The ratio of the two works predicts the signed high-to-low initial current ratio at both radial counters.",
                [
                    ("Work at 8", interval(f["originalWork"]["8"])),
                    ("Work at 16", interval(f["originalWork"]["16"])),
                    (
                        "Forecast current ratio at 64 versus 8",
                        interval(f["predictedCurrentRatio"]),
                    ),
                ],
            ),
            frame(
                "Increase the kick to 64",
                "The original bound-mode sensor takes new signed readings at zero impulse and at opposite kicks. Its funded encoder pays each local report.",
                "Ada and Bea",
                "The first 10 new reports close by Ada credit {:,} and Bea credit {:,}".format(
                    orig["clocks"]["Ada"]["read"][9], orig["clocks"]["Bea"]["read"][9]
                ),
                "The new work lies inside the chamber forecast. A fixed continuum momentum mixture with convex energy and additive kicks requires a larger value.",
                [
                    ("Chamber forecast", interval(f["predictedWork64"])),
                    ("Measured work", interval(orig["work"]["64"])),
                    (
                        "Minimum under the convex account",
                        str(
                            Decimal(str(f["minimumConvexWork"])).quantize(
                                Decimal(".001"), rounding=ROUND_FLOOR
                            )
                        ),
                    ),
                ],
            ),
            frame(
                "Read both radial populations",
                "Count the exterior population on each side of the short-dwell comparison after positive and negative kicks.",
                "Ada and Bea",
                "26 signed reports completed by Ada credit {:,} and Bea credit {:,}".format(
                    orig["clocks"]["Ada"]["read"][-1], orig["clocks"]["Bea"]["read"][-1]
                ),
                "Both counters register outward flow at the smaller positive kick and inward flow at the larger one.",
                [
                    ("Ratio at bin 32", interval(orig["apertures"]["32"]["ratio"])),
                    ("Ratio at bin 64", interval(orig["apertures"]["64"]["ratio"])),
                    ("Transfers", orig["paid"]),
                ],
            ),
            frame(
                "Change the initial signs",
                "Alternate the signs on neighbouring radial amplitudes while keeping every starting population fixed. Apply the same impulses.",
                "Ada and Bea",
                "Same 26 report appointments on their respective books",
                "The currents at both kick settings reverse. The work at 64 also reverses.",
                [
                    ("Work at 64", interval(alt["work"]["64"])),
                    (
                        "Bin 64 current at kick 8",
                        interval(alt["apertures"]["64"]["currents"]["8"]),
                    ),
                    (
                        "Bin 64 current at kick 64",
                        interval(alt["apertures"]["64"]["currents"]["64"]),
                    ),
                ],
            ),
            frame(
                "Shift the energy reference",
                "Raise the prepared Hamiltonian by three energy units while keeping the independent phase reference fixed.",
                "Ada and Bea",
                "Final reports at Ada credit 51,277 and Bea credit 102,954",
                "All 16 population words recur exactly and the work intervals overlap. The zero-kick energy changes relative to the separate reference.",
                [
                    ("Unchanged population words per observer", 16),
                    ("Measured energy shift", interval(d["referenceShift"])),
                    ("Old zero-kick energy", interval(orig["zero"])),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    deck = cards()
    path = HERE / "replay.json"
    if args.record:
        path.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    else:
        assert json.loads(path.read_bytes()) == deck
    print(deck["id"], len(deck["frames"]), "observer comparisons")

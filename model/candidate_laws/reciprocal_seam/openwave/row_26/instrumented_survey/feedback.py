"""Test a birth-current-controlled reflector on independently prepared nine-face copies."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from ....electric import ElectricField
from ..rim_capacity.acquire import require

HERE = Path(__file__).resolve().parent


def experiment():
    survey = json.loads((HERE / "readings.json").read_text())
    currents = json.loads((HERE / "ordinary-stress.json").read_text())[
        "paired_current_transfer"
    ]
    archive, replay = survey["archive"], survey["replay"]
    edges = [tuple(e) for e in archive["edges"]]
    sender, reflector = 0, 3
    tap = tuple(archive["installations"][sender][2])
    mark = replay["native"]["signatures"][sender]
    ordinary = dict(zip(edges, archive["archived_field"], strict=True))
    marked = {e: ordinary[e] + inc for e, inc in zip(edges, mark, strict=True)}
    first = next(
        r
        for r in replay["launches"][sender]["remote"]
        if r["station_index"] == reflector
    )
    tick = first["reply"]

    def read(opened):
        faces = [
            f
            for i, f in enumerate(archive["faces"])
            if opened or i != archive["instrument_faces"][reflector]
        ]
        blank = ElectricField(edges, ordinary, faces=faces)
        pulse = ElectricField(edges, marked, faces=faces)
        for _ in range(tick):
            blank.step()
            pulse.step()
        return Q(pulse.read(*tap) - blank.read(*tap))

    closed, opened = read(False), read(True)
    require(
        opened - closed == Q(first["reply_change"]) == -Q(1, 27),
        "Failed native forced-reflector control",
    )

    def mean(setting):
        # Collect the two signed receipts on the pilot copy before choosing
        # the booking. Keep every zero-current pilot in the denominator.
        probability = Q(currents[setting]["equal_transfers"])
        return probability * opened + (1 - probability) * closed

    delta = mean("held") - mean("ordinary")
    require(delta == -Q(1, 4752), "Wrong adaptive material-pilot prediction")
    return dict(
        source_owners=archive["owners"],
        birth_pairs=archive["birth_pairs"],
        field_sender=archive["installations"][sender][0],
        field_reflector=archive["installations"][reflector][0],
        reply_appointment=tick,
        forced_closed_return=str(closed),
        forced_open_return=str(opened),
        adaptive_ordinary_mean=str(mean("ordinary")),
        adaptive_held_mean=str(mean("held")),
        adaptive_held_change=str(delta),
        fixed_booking_held_change="0",
        material_energy_held_change=currents["measured_material_energy_change"],
        scope="Matched independent pilot and signal copies. The two birth receipts select the far-face shutter. Every fixed-booking optical arm is shared by the held and ordinary pilots. The readout is a signed electric return amplitude.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(experiment(), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "feedback.json").read_text(), "Changed adaptive return assay"
        )
        print(
            "Verified the independently controlled optical return on the same birth-current source."
        )
    else:
        print(out, end="")

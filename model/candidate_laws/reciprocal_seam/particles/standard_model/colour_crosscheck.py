"""Check every quark trial using an independent 32-dimensional exterior representation."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "colour-crosscheck.json"


def lift(h):
    a = np.zeros((32, 32), complex)
    for column in range(32):
        for j in range(5):
            if not column & (1 << j):
                continue
            rest = column ^ (1 << j)
            remove_sign = (-1) ** ((column & ((1 << j) - 1)).bit_count())
            for i in range(5):
                if rest & (1 << i):
                    continue
                insert_sign = (-1) ** ((rest & ((1 << i) - 1)).bit_count())
                a[rest | (1 << i), column] += h[i, j] * insert_sign * remove_sign
    return a


def assay():
    shots = json.loads((HERE / "quark-channels.json").read_bytes())
    native = json.loads((HERE / "gauge-mass-constraints.json").read_bytes())
    eye = np.eye(5)
    t = []
    for i, j in combinations(range(3), 2):
        e = np.outer(eye[i], eye[j])
        t.extend([(e + e.T) / 2, -0.5j * (e - e.T)])
    t.extend(
        [np.diag([1, -1, 0, 0, 0]) / 2, np.diag([1, 1, -2, 0, 0]) / (2 * np.sqrt(3))]
    )
    derived = [lift(a) for a in t]
    casimir = sum(a @ a for a in derived)
    y = lift(np.diag([1 / 3, 1 / 3, 1 / 3, -0.5, -0.5])).diagonal().real
    t3 = lift(np.diag([0, 0, 0, 0.5, -0.5])).diagonal().real
    q = y + t3
    centre = np.exp(2j * np.pi / 3 * lift(np.diag([1, 1, 1, 0, 0])).diagonal().real)
    assert np.allclose(casimir, np.diag(casimir.diagonal()))
    assert all(
        abs(q[i] + q[31 - i]) < 1e-13
        and abs(centre[i].conjugate() - centre[31 - i]) < 1e-13
        for i in range(32)
    )
    charge_misses = colour_misses = casimir_misses = 0
    for f in shots["fixtures"]:
        for rec in f["fillings"]:
            i = sum(1 << j for j in rec["occupied_labels"])
            charge_misses += int(
                abs(rec["measured_charge"] - q[i])
                > rec["charge_simultaneous_99_radius"] + 1e-8
            )
            z = np.array(rec["independent_colour_centre_XY"])
            colour_misses += int(
                np.max(np.abs(z - [centre[i].real, centre[i].imag]))
                > rec["centre_simultaneous_99_radius_including_compilation"]
            )
            casimir_misses += int(
                abs(rec["measured_C2_from_swaps"] - casimir[i, i]) > 1e-8
            )
    assert (charge_misses, colour_misses, casimir_misses) == (0, 0, 0)
    for rec in native["commissioned_hypercharge_character_readouts"]:
        i = sum(v << j for j, v in enumerate(rec["occupation"]))
        assert int(round(6 * y[i])) % 6 == rec["sixth_turn_character"]
    return {
        "checked_fresh_charge_colour_pairs": sum(
            len(f["fillings"]) for f in shots["fixtures"]
        ),
        "charge_interval_misses": charge_misses,
        "colour_centre_interval_misses": colour_misses,
        "casimir_mismatches": casimir_misses,
        "conjugate_pairs_checked": 16,
        "sixth_turns_checked": 32,
        "meaning": "Independent exterior-algebra matrices compute the full sum of eight squared colour generators and Q=Y+T3. The colour orientation is a single convention shared by all fillings. These checks identify representations in the controlled instrument.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    measured = assay()
    if args.verify:
        if measured != json.loads(OUT.read_bytes()):
            raise ValueError("Colour comparison changed")
        print(
            "Verified charge, triality and all eight Casimir contributions on 64 preparations."
        )
    else:
        print(json.dumps(measured, indent=2))

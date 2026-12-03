"""Compute the degree of the compensated electric turn on each held colour multiplet."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames

from ...particles.standard_model import quark_channels

HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "internal-winding.json"


def exact_meters():
    """Synthesize the two diagonal targets from the registered signed port generators."""
    colour_frame, weak_frame = oriented_cell_frames()
    colour_frame /= sp.sqrt(sp.simplify(colour_frame[:, 0].dot(colour_frame[:, 0])))
    weak_frame /= sp.sqrt(sp.simplify(weak_frame[:, 0].dot(weak_frame[:, 0])))
    charge, compensation = sp.zeros(5), sp.zeros(5)
    charge_weights = []
    for port in range(12):
        v, w = colour_frame[:, port], weak_frame[:, port]
        x, y, z = v
        cross = sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        colour = (sp.eye(3) - v * v.T - sp.I * cross) / 2
        weak = (
            -(
                sp.eye(2)
                + sum((a * b for a, b in zip(w, PAULI, strict=True)), sp.zeros(2))
            )
            / 2
        )
        generator = sp.diag(colour, weak)
        electric_weight = sp.Rational(1, 12) - w[2] / 4
        # The even traceless second moment selects the z-axis colour generator.
        colour_weight = sp.Rational(5, 4) * (z**2 - sp.Rational(1, 3))
        charge += electric_weight * generator
        compensation += colour_weight * generator
        charge_weights.append(float(electric_weight))

    charge = charge.applyfunc(sp.simplify)
    compensation = compensation.applyfunc(sp.simplify)
    if 3 * charge != sp.diag(1, 1, 1, 0, -3) or 3 * compensation != sp.diag(
        1, 1, -2, 0, 0
    ):
        raise ValueError("Native port combination differs from the registered targets")
    return (
        tuple(charge.diagonal()),
        tuple(compensation.diagonal()),
        np.array(charge_weights),
    )


def observed_component(record, shots, weights, charge, colour_turns):
    """Decode deposited signed-port counts and the two centre quadratures on this filling."""
    labels = record["occupied_labels"]
    port_signs = 2 * np.array(record["signed_pointer_plus_by_port"]) / shots - 1
    measured_charge = (
        len(labels) * (weights @ port_signs) / np.sin(quark_channels.ANGLE)
    )
    measured_xy = 2 * np.array(record["colour_centre_plus_XY"]) / shots - 1
    centre = np.exp(2j * np.pi * float(colour_turns))
    charge_radius = record["charge_simultaneous_99_radius"]
    centre_radius = record["centre_simultaneous_99_radius_including_compilation"]
    if abs(measured_charge - record["measured_charge"]) > 6e-10:
        raise ValueError(
            f"Electric decoder disagrees with the deposited reading on {labels}"
        )
    if not np.allclose(
        measured_xy, record["independent_colour_centre_XY"], atol=6e-10, rtol=0
    ):
        raise ValueError(
            f"Centre decoder disagrees with the deposited readings on {labels}"
        )
    if abs(measured_charge - float(charge)) > charge_radius:
        raise ValueError(f"{labels} misses its exact charge")
    if np.max(abs(measured_xy - [centre.real, centre.imag])) > centre_radius:
        raise ValueError(f"{labels} misses its exact ideal centre turn")
    return {
        "occupied_labels": labels,
        "charge_reading": round(float(measured_charge), 9),
        "charge_simultaneous_99_radius": charge_radius,
        "centre_XY_reading": measured_xy.round(9).tolist(),
        "centre_simultaneous_99_radius_including_compilation": centre_radius,
    }


def multiplet(colours, lower_weak, electric, compensator, records, shots, weights):
    components = []
    windings = []
    for colour_basis in combinations(range(3), colours):
        labels = colour_basis + ((4,) if lower_weak else ())
        charge = sum(electric[i] for i in labels)
        colour_turns = sum(compensator[i] for i in labels)
        # On this coordinate the ideal W(theta) is exp(i*theta*(charge-colour_turns))
        # for every theta. The exponent gives the degree without phase unwrapping.
        weight = sp.Rational(charge - colour_turns)
        if weight.q != 1:
            raise ValueError(f"The compensated comparison fails to close on {labels}")
        windings.append(int(weight))
        components.append(
            observed_component(records[labels], shots, weights, charge, colour_turns)
        )
    degree = sum(windings)
    per_colour = sp.Rational(degree, len(windings))
    expected_charge = sp.Rational(colours, 3) - lower_weak
    if per_colour != expected_charge:
        raise ValueError(
            "The determinant degree per colour fails the independent charge relation"
        )
    return {
        "occupied_colour_count": colours,
        "lower_weak_occupancy": lower_weak,
        "individual_component_degrees": windings,
        "determinant_degree": degree,
        "degree_per_colour_dimension": str(per_colour),
        "level202_component_records_in_winding_order": components,
    }


def audit():
    electric, compensator, weights = exact_meters()
    record_bytes = quark_channels.OUT.read_bytes()
    panel = json.loads(record_bytes)
    (fixture,) = (f for f in panel["fixtures"] if f["board"] == "l202")
    records = {tuple(r["occupied_labels"]): r for r in fixture["fillings"]}
    _, reference_weights, compiled, error = quark_channels.sheet()
    ideal_centre = np.diag(np.exp(2j * np.pi * np.array(compensator, dtype=float)))
    if not np.allclose(weights, reference_weights, atol=1e-12, rtol=0):
        raise ValueError(
            "Analytical meter weights disagree with the commissioned pulse panel"
        )
    if np.linalg.norm(compiled - ideal_centre, ord=2) > error + 1e-12:
        raise ValueError("Colour turn fails its calibration allowance")
    return {
        "fixture": fixture["birth"],
        "quark_channels_sha256": sha256(record_bytes).hexdigest(),
        "shots_per_setting": panel["shots_per_setting"],
        "single_stock_charge_diagonal_in_e": list(map(str, electric)),
        "single_stock_traceless_colour_diagonal": list(map(str, compensator)),
        "loop": "W(theta)=exp(i theta Q/e) exp(-i theta C) on each held exterior filling, for 0 <= theta <= 2 pi.",
        "scope": (
            "The degrees follow exactly from the ideal calibrated generators. "
            "The electric and centre counts come from separately commissioned held preparations "
            "on the Level 202 port layout. The path parameter is the setting of the comparison."
        ),
        "multiplets": [
            multiplet(
                colours,
                weak,
                electric,
                compensator,
                records,
                panel["shots_per_setting"],
                weights,
            )
            for colours in (0, 1, 2)
            for weak in (0, 1)
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = audit()
    if args.verify:
        if result != json.loads(OUTPUT.read_bytes()):
            raise ValueError("The internal determinant winding comparison changed")
        print(
            "Verified both exact generators, six determinant degrees and fourteen Level 202 readings."
        )
    else:
        print(json.dumps(result, indent=2))

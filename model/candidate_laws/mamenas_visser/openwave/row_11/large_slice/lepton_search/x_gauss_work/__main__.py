"""Compare Coulomb and transverse midpoint work on the held X bookings."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational, eye, ones, zeros

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..dressed_flux.__main__ import STEP, geometry
from ..persistent_x_loop.__main__ import (
    EDGES,
    archive_panels,
    branch_instrument,
    graph_meters,
    lab,
    visit_permutations,
)
from ..electron_spin_charge import charge_readout
from ..x_hop_reciprocity.__main__ import exact_field_path, supplied_gate
from ..x_loop_work.__main__ import SIGNS, itinerary


OUT = Path(__file__).with_name("receipt.json")
H = Rational(str(STEP))


def displacement(source, receiver):
    """Read the signed unit increment of the booked seam."""
    out = zeros(30, 1)
    if source != receiver:
        index = lab.law.LABELLING.index(tuple(sorted((source, receiver))))
        out[index] = 1 if source < receiver else -1
    return out


def midpoint_response(laplacian, duration):
    """Project a free electric launch onto every later midpoint electric dial."""
    prev, this = zeros(30), -H * eye(30)
    out = []
    for _ in range(duration):
        next_potential = 2 * this - prev - H**2 * laplacian * this
        out.append((prev - next_potential) / (2 * H))
        prev, this = this, next_potential
    return out


def work_response(hops, midpoints, transverse):
    return Matrix.vstack(*[
        displacement(source, receiver).T * midpoints[step] * transverse
        for step, (source, receiver) in enumerate(hops)
        if source != receiver
    ])


def meters(hops, initial, boundary, curl, coulomb):
    """Read midpoint work and staggered energy independently throughout the route."""
    prev, this = zeros(30, 1), -H * initial
    energy = initial.dot(initial) / 2
    laplacian = curl.T * curl
    transverse_work = []
    for source, receiver in hops:
        link = displacement(source, receiver)
        current = -link / H
        next_potential = 2 * this - prev + H**2 * (current - laplacian * this)
        first_e, second_e = (prev - this) / H, (this - next_potential) / H
        first_t, second_t = first_e - coulomb[:, source], second_e - coulomb[:, receiver]
        assert boundary * first_e == eye(12)[:, source] - ones(12, 1) / 12
        assert boundary * second_e == eye(12)[:, receiver] - ones(12, 1) / 12
        assert boundary * first_t == boundary * second_t == zeros(12, 1)
        assert not first_t.dot(coulomb[:, source]) and not second_t.dot(coulomb[:, receiver])
        coulomb_work = ((coulomb[:, source] + coulomb[:, receiver]).dot(link)) / 2
        other_work = (first_t + second_t).dot(link) / 2
        new_energy = (second_e.dot(second_e) + (curl * this).dot(curl * next_potential)) / 2
        coulomb_gain = (coulomb[:, receiver].dot(coulomb[:, receiver])
                        - coulomb[:, source].dot(coulomb[:, source])) / 2
        assert coulomb_work == coulomb_gain == 0
        assert new_energy - energy == other_work
        if source != receiver:
            transverse_work.append(Fraction(other_work))
        else:
            assert other_work == 0
        prev, this, energy = this, next_potential, new_energy
    return transverse_work


def recorded_words(incoming, visits, orientation, stock, permutations, rhs, divergence):
    compared = branch_instrument(
        incoming, visits, orientation, "dressed", stock, permutations, rhs, divergence,
    )
    assert max(compared["Gauss_mismatch_by_appointment"]) == 0
    words = compared["whole_parity_word_face_and_x_reads"]
    assert all(traveled == 1 / 64 for _, traveled, _ in words)
    return {tuple(word): Fraction(match) / Fraction(traveled) for word, traveled, match in words}


def run():
    panels, archive = archive_panels()
    native_boundary, native_curl, _ = geometry(lean_labels(cell()))
    boundary, curl = (Matrix(np.asarray(matrix, dtype=int).tolist())
                      for matrix in (native_boundary, native_curl))
    vertex_uniform = ones(12) / 12
    green = (boundary * boundary.T + vertex_uniform).inv()
    coulomb = boundary.T * green * (eye(12) - vertex_uniform)
    transverse = eye(30) - coulomb * boundary
    assert boundary * coulomb == eye(12) - vertex_uniform
    assert curl.rank() == 19 and curl * coulomb == zeros(20, 12)
    assert transverse.T == transverse and transverse**2 == transverse
    assert boundary * transverse == zeros(12, 30)
    coulomb_energies = tuple(coulomb[:, port].dot(coulomb[:, port]) / 2 for port in range(12))
    assert len(set(coulomb_energies)) == 1

    routes = [itinerary(visits, SIGNS[0])[0] for _, _, _, visits in panels]
    assert routes[1] == routes[2]
    midpoint = midpoint_response(curl.T * curl, 1 + max(map(len, routes)))
    work_maps = [work_response(hops, midpoint, transverse) for hops in routes]
    pure = [[gain for _, gain in exact_field_path(hops, native_boundary, native_curl)[0]]
            for hops in routes]

    # Set the shared launch solely from the first two sweeps. Hold its profile at sweep 1000.
    paired = Matrix.vstack(*work_maps[:2])
    target = -Matrix([*pure[0], *pure[1]])
    gram = paired * paired.T
    assert gram.rank() == 6
    launch = paired.T * gram.inv() * target
    assert boundary * launch == zeros(12, 1) and paired * launch == target
    launch_energy = launch.dot(launch) / 2
    assert launch_energy > 0

    _, rhs, divergence = graph_meters()
    permutations = visit_permutations()
    rows = []
    for panel, hops, expected, response in zip(panels, routes, pure, work_maps, strict=True):
        sweep, orientation, incoming, visits = panel
        assert all(itinerary(visits, word)[0] == hops for word in SIGNS)
        accounts = {}
        charge = charge_readout(incoming[0, :, 0])
        assert charge["source_minus_clear_reference_coulomb_units"] == 1
        x_tag = recorded_words(incoming, visits, orientation, "x", permutations, rhs, divergence)
        y_tag = recorded_words(incoming, visits, orientation, "y", permutations, rhs, divergence)
        assert set(x_tag.values()) == {1} and set(y_tag.values()) == {0}
        profiles = {
            "cold": (0, hops),
            "held_launch": (1, hops),
            "half_amplitude": (Rational(1, 2), hops),
            "opposite_phase": (-1, hops),
            "one_booking_early": (1, [(8, 8), *hops]),
        }
        for name, (amplitude, addressed_hops) in profiles.items():
            energy_launch = coulomb[:, 8] + amplitude * launch
            measured = meters(addressed_hops, energy_launch, boundary, curl, coulomb)
            read_response = response if addressed_hops is hops else work_response(
                addressed_hops, midpoint, transverse,
            )
            assert measured == list(Matrix(expected) + amplitude * read_response * launch)
            comparison = supplied_gate(measured, x_tag, "blank")
            assert comparison["joint_full_arrival_and_X_probability"] == (
                "1/8" if name == "held_launch" else "0"
            )
            accounts[name] = {
                "midpoint_work": list(map(str, measured)),
                "midpoint_work_decimal": list(map(float, measured)),
                "joint_X_and_full_arrival_with_no_material_debit":
                    comparison["joint_full_arrival_and_X_probability"],
                "probability_by_completed_crossings": comparison["probability_by_completed_crossings"],
            }

        delivered_y = supplied_gate([Fraction(0)] * 3, y_tag, "blank")
        assert delivered_y["probability_by_completed_crossings"][-1] == "1/8"
        assert delivered_y["joint_full_arrival_and_X_probability"] == "0"
        for parked_field in (coulomb[:, 8], coulomb[:, 8] + launch):
            assert not meters([(8, 8)] * len(hops), parked_field, boundary, curl, coulomb)
        rows.append({
            "sweep": sweep,
            "orientation": orientation,
            "booked_bytes_in_read_order": [
                f"{byte:02x}" for i, byte in visits if i < 30 and lab.law.LABELLING[i] in EDGES
            ],
            "source_minus_clear_reference_coulomb_units": 1,
            "accounts": accounts,
            "charged_loop_probability_with_Y": delivered_y["probability_by_completed_crossings"][-1],
            "Y_loop_read_as_X": delivered_y["joint_full_arrival_and_X_probability"],
        })

    return {
        "archive": archive,
        "field_step_model_time_units": STEP,
        "coulomb_energy_of_each_unit_mark_location": str(coulomb_energies[0]),
        "coulomb_energy_difference_on_all_booked_crossings": "0",
        "calibration_sweeps": [panels[0][0], panels[1][0]],
        "held_sweep": panels[-1][0],
        "transverse_launch_seam_order": lab.law.LABELLING,
        "cold_magnetic_reference_transverse_launch": list(map(str, launch)),
        "signed_electric_circulations_in_committed_face_order": list(map(float, curl * launch)),
        "independent_work_constraints": gram.rank(),
        "minimum_initial_electric_energy_at_cold_magnetic_reference": str(launch_energy),
        "initial_electric_energy_decimal": float(launch_energy),
        "sweeps": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    report = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().write:
        OUT.write_text(report)
    elif OUT.read_text() != report:
        raise SystemExit("Coulomb and transverse work comparisons differ from the receipt")
    print("Verified longitudinal work and the held transverse X loop controls.")

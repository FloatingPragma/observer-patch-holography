"""Read field energy and separately compensated material work on a tagged X loop."""

import argparse
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from ..direct_x_arrival import booking, signed_generator
from ..dressed_flux.__main__ import STEP, geometry
from ..persistent_x_loop.__main__ import EDGES, archive_panels, lab


OUT = Path(__file__).with_name("receipt.json")
TOL = 2e-11
SHOTS = 2**20
SIGNS = tuple(product((1, -1), repeat=3))


def itinerary(visits, signs):
    """Select the branch taking each of the three archived face contacts."""
    port = 8
    retained = iter(signs)
    hops, source_turns = [], []
    for seam, bank in visits:
        pair = (*lab.law.LABELLING, lab.PORTS)[seam]
        previous = port
        if pair in EDGES and signs:
            assert port in pair
            port = pair[1] if port == pair[0] else pair[0]
            apply_turn = next(retained) < 0
        else:
            apply_turn = True
        if port in pair and apply_turn:
            source_turns.append(lab.sim.rotation(*pair, bank.bit_count())[3:, 3:])
        hops.append((previous, port))
    assert port == 8
    return hops, source_turns


def field_read(hops, h, boundary, curl):
    """Read the on-path staggered field and a separate midpoint work comparator."""
    rest_load = np.eye(12)[8] - 1/12
    electric0 = boundary.T @ np.linalg.solve(boundary @ boundary.T + np.ones((12, 12))/12, rest_load)
    a0 = np.zeros(30)
    a1 = -h*electric0
    energy0 = np.dot(electric0, electric0)/2
    energy = [energy0]
    seam_work, hop_indices = [], []
    link_aggregate = np.zeros(30)
    max_gauss_residual = 0.
    for step, (source, receiver) in enumerate(hops):
        displacement = np.zeros(30)
        if source != receiver:
            edge = tuple(sorted((source, receiver)))
            displacement[lab.law.LABELLING.index(edge)] = 1 if source < receiver else -1
            np.testing.assert_array_equal(boundary @ displacement, np.eye(12)[receiver] - np.eye(12)[source])
            hop_indices.append(step)
        link_aggregate += displacement
        current = -displacement/h
        a2 = 2*a1-a0 + h*h*(current - curl.T @ (curl @ a1))
        previous_e, next_e = (a0-a1)/h, (a1-a2)/h
        np.testing.assert_allclose(next_e-previous_e,
                                   h*(curl.T @ (curl @ a1) - current), atol=TOL, rtol=0)
        need = np.eye(12)[receiver] - 1/12
        max_gauss_residual = max(max_gauss_residual, float(abs(boundary @ next_e - need).max()))
        energy.append(float((next_e @ next_e + (curl @ a1) @ (curl @ a2))/2))
        seam_work.append(float(-h * (previous_e + next_e) @ current/2))
        np.testing.assert_allclose(energy[-1]-energy[-2], seam_work[-1], atol=TOL, rtol=0)
        a0, a1 = a1, a2
    assert max_gauss_residual < TOL
    last_e = (a0-a1)/h
    static = electric0 + link_aggregate
    np.testing.assert_allclose(boundary @ static, rest_load, atol=TOL, rtol=0)
    np.testing.assert_allclose(energy[-1]-energy0, sum(seam_work), atol=TOL, rtol=0)
    magnetic = (curl @ a0) @ (curl @ a1) / 2
    return {
        "booked_hop_indices_zero_based": hop_indices,
        "midpoint_work_on_each_hop": np.round(np.take(seam_work, np.array(hop_indices, dtype=int)), 12).tolist(),
        "total_midpoint_work": round(sum(seam_work), 12),
        "staggered_field_gain": round(energy[-1] - energy0, 12),
        "electric_gain": round(float((last_e @ last_e - electric0 @ electric0)/2), 12),
        "staggered_magnetic_gain": round(float(magnetic), 12),
        "static_three_link_gain": round(float((static @ static - electric0 @ electric0)/2), 12),
        "terminal_electric_distance_from_static_read": round(float(np.linalg.norm(last_e-static)), 12),
        "all_Gauss_residuals_below": TOL,
    }


def material_laws(turns, basis):
    """One carried store meters all marked rotations on the selected route."""
    material = np.eye(3, dtype=complex)
    metered = np.eye(3 * LEVELS, dtype=complex)
    for turn in turns:
        in_clock = basis.conj().T @ turn @ basis
        material = in_clock @ material
        metered = store_lift(in_clock) @ metered
    initial = np.arange(3)*LEVELS+COLD_STORE
    probabilities = abs(metered[:, initial].reshape(3, LEVELS, 3))**2
    np.testing.assert_allclose(probabilities.sum(axis=1), abs(material)**2, atol=TOL, rtol=0)
    # Independent terminal readings of material level and store level.
    final_total = np.arange(3)[:, None] + np.arange(LEVELS)[None, :]
    initial_total = np.arange(3) + COLD_STORE
    allowed = final_total[:, :, None] == initial_total
    np.testing.assert_array_equal(probabilities[~allowed], 0)
    return probabilities, allowed


def material_read(incoming, visits, basis, date, retained):
    distribution = abs(basis.conj().T @ incoming[0, :, 0])**2
    words = SIGNS if retained else ((),)
    acceptance = 1/8 if retained else 1.
    branches = []
    allowed = None
    for signs in words:
        _, turns = itinerary(visits, signs)
        probabilities, allowed = material_laws(turns, basis)
        branches.append(probabilities * distribution[None, None, :])
    branches = np.array(branches) * acceptance/len(words)
    assert allowed is not None
    simulated = []
    cumulative = np.r_[1-acceptance, branches.ravel()]
    np.testing.assert_allclose(cumulative.sum(), 1, atol=TOL, rtol=0)
    level_delta = np.arange(3)[:, None, None] - np.arange(3)[None, None, :]
    gain = np.broadcast_to(level_delta > 0, allowed.shape)
    loss = np.broadcast_to(level_delta < 0, allowed.shape)
    for lab_id in (870327, 870331):
        rng = np.random.default_rng([lab_id, date, int(retained)])
        bank = rng.multinomial(SHOTS, cumulative / cumulative.sum())
        read = bank[1:].reshape(branches.shape)
        np.testing.assert_array_equal(read[:, ~allowed], 0)
        simulated.append({
            "seed": lab_id, "accepted": int(read.sum()), "other_starts": int(bank[0]),
            "raw_material_gains": int(read[:, gain].sum()),
            "raw_material_losses": int(read[:, loss].sum()),
            "work_store_debits": int(read[:, :, :COLD_STORE, :].sum()),
            "work_store_credits": int(read[:, :, COLD_STORE+1:, :].sum()),
            "counts_by_initial_clock_final_clock_and_store": read.sum(axis=0).transpose(2, 0, 1).tolist(),
            "uncompensated_material_losses_or_gains": int(read[:, ~allowed].sum()),
        })
    return {
        "raw_material_gain_per_accepted_start": round(float(branches[:, gain].sum()/acceptance), 12),
        "raw_material_loss_per_accepted_start": round(float(branches[:, loss].sum()/acceptance), 12),
        "clock_resolved_input_probabilities_on_original_X": np.round(distribution, 12).tolist(),
        "two_banks_per_start": simulated,
    }


def run():
    panels, input_receipt = archive_panels()
    boundary, curl, _ = geometry(lean_labels(cell()))
    _, _, turn, calibration = booking()
    values, meter = signed_generator(calibration, turn)
    gap = float(values[-1])
    np.testing.assert_allclose(values, [-gap, 0, gap], atol=TOL, rtol=0)
    rows = []
    for date, orientation, incoming, visits in panels:
        traveled, _ = itinerary(visits, SIGNS[0])
        at_rest, _ = itinerary(visits, ())
        flight = field_read(traveled, STEP, boundary, curl)
        park = field_read(at_rest, STEP, boundary, curl)
        assert flight["static_three_link_gain"] == 1.5 and flight["staggered_field_gain"] > 0
        assert park["staggered_field_gain"] == 0
        rows.append({
            "sweep": date, "orientation": orientation, "retained_field": flight, "rest_field": park,
            "retained_material_meter": material_read(incoming, visits, meter, date, True),
            "ordinary_material_meter": material_read(incoming, visits, meter, date, False),
        })
    # Six banks covering each control and date, and three separate frequencies.
    radius = sqrt(log(2*len(rows)*2*2*3/.01)/(2*SHOTS))
    return {
        "archive": input_receipt,
        "material_clock": calibration, "phase_rung_gap_radians_per_reference_service": round(gap, 12),
        "supplied_field_time_step_model_units": STEP,
        "trials_per_bank": SHOTS, "simultaneous_99_probability_half_width_per_original_start": round(radius, 12),
        "sweeps": rows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    report = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(report)
    elif OUT.read_text() != report:
        raise SystemExit("Joined X field and material work readings differ from the receipt")
    print("Verified archived X loops, independent Ampère work and all compensated clock transitions.")

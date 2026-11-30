"""Read field work on two booked orders with the same persistent link word."""

import argparse
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..charged_address_doublet.__main__ import clean, close
from ..collective_scalar_clock.__main__ import ensemble
from ..scalar_booked_return.__main__ import EARLY, PORTS, SEAMS, archive_booking, detours, mark_frames, route_receipt
from ..scalar_return_circulation.__main__ import scalar_records
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.dressed_flux.__main__ import STEP, geometry
from ...lepton_search.electron_spin_charge import charge_readout


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
LINK_INDEX = {edge: index for index, edge in enumerate(SEAMS)}
FIELD_READER = (0, 1)
LOADS = np.eye(12) - 1/12
TOLERANCE = 2e-11
PRIME = 65537
WORK_THRESHOLD = 1
SHOTS = 2**20
SEEDS = (841213, 841223)
RADIUS = sqrt(log(2 * len(SEEDS) * 8 * 2 * 6 / .01) / (2 * SHOTS))


def currents(calendar, visits, source):
    loads = [source]
    entries = np.zeros((len(calendar), len(SEAMS)), dtype=np.int64)
    chosen = set(visits)
    for k, appointment in enumerate(calendar):
        previous = loads[-1]
        destination = previous
        if appointment in chosen:
            pair = appointment[2]
            assert previous in pair
            destination = sum(pair) - previous
            entries[k, LINK_INDEX[pair]] = 1 if previous < destination else -1
        loads.append(destination)
    assert (entries != 0).sum() == len(visits)
    return entries, loads


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOLERANCE, rtol=0)


def read_timed_field(calendar, displacements, addresses, initial, boundary, curl):
    previous, present = np.zeros(len(SEAMS)), -STEP*initial
    stiffness = curl.T @ curl
    energy = initial @ initial / 2
    start_energy = energy
    accumulated = 0.
    meters = []
    for t, (job, displacement) in enumerate(zip(calendar, displacements, strict=True)):
        future = 2*present - previous - STEP**2*(stiffness @ present) - STEP*displacement
        before, after = (previous-present)/STEP, (present-future)/STEP
        check(boundary @ before, LOADS[addresses[t]])
        check(boundary @ after, LOADS[addresses[t+1]])
        check(after-before, STEP*(stiffness @ present)+displacement)
        work = (before+after) @ displacement / 2
        updated = (after @ after + (curl @ present) @ (curl @ future))/2
        check(updated-energy, work)
        accumulated += work
        if displacement.any():
            link, = np.flatnonzero(displacement)
            meters.append({"appointment": job, "marked_addresses": addresses[t:t+2],
                           "signed_charge_and_seam_step": int(displacement[link]),
                           "before_and_after_electric_read": [before[link], after[link]],
                           "midpoint_work": work, "independent_field_energy_change": updated-energy})
        previous, present, energy = present, future, updated
    check(accumulated, energy-start_energy)
    return {"crossings": meters, "total_work": accumulated, "field_gain": energy-start_energy,
            "held_electric": after, "held_face": curl @ present,
            "held_previous_face": curl @ previous, "work_above_one_unit": bool(accumulated > WORK_THRESHOLD)}


def modular_difference(right, left, curl):
    """Reduce the rational zero-start difference, whose denominators are powers of two."""
    h = pow(4, -1, PRIME)
    assert STEP == .25
    matrix = (2*np.eye(len(SEAMS), dtype=np.int64) - (h*h % PRIME) * (curl.T @ curl)) % PRIME
    previous = np.zeros(len(SEAMS), dtype=np.int64)
    present = previous.copy()
    for difference in right-left:
        previous, present = present, (matrix @ present - previous - h*difference) % PRIME
    electric = (4*(previous-present)) % PRIME
    faces = (curl @ present) % PRIME
    assert electric[LINK_INDEX[FIELD_READER]] != 0 and faces.any()
    return {"prime": PRIME, "electric_residue": electric.tolist(), "face_residue": faces.tolist()}


def herald(scalar, direct_work, return_work, right, rngs):
    """Copy a single timed-work threshold bit on the same prepared return."""
    labels = list(dict.fromkeys((direct_work, return_work)))
    squares = abs(scalar)**2
    flags_and_tags = np.stack((squares[0].sum(axis=0), squares[1:].sum(axis=(0, 1))), axis=-1)
    law = np.zeros((2, len(labels), 2, 2))
    for i, herald_sign in enumerate((1, -1)):
        for j, kept in enumerate(labels):
            direct = int(direct_work == kept)
            detour = int(return_work == kept)
            law[i, j] = ((direct + herald_sign*(1-2*right)*detour)/2)**2 * flags_and_tags
    wrong = .5 if len(labels) == 2 else 0.
    close(law[1-right].sum(), wrong)
    close(law[1-right, :, 1, 0].sum(), 1/36 if wrong else 0)
    banks = []
    for rng in rngs:
        counts = rng.multinomial(SHOTS, law.ravel()/law.sum()).reshape(law.shape)
        assert abs(counts[1-right].sum()/SHOTS-wrong) < RADIUS
        assert abs(counts[1-right, :, 1, 0].sum()/SHOTS-law[1-right, :, 1, 0].sum()) < RADIUS
        banks.append(counts.tolist())
    return {"work_bits": labels, "wrong_herald_probability": wrong,
            "held_counts_by_herald_work_flag_tag": banks}


def panel(calendar, route, right, frames, axes, boundary, curl, coulomb, scalar, rngs):
    verified = route_receipt(calendar, route, right, EARLY, frames, axes)
    direct, direct_addresses = currents(calendar, [verified["direct_appointment"]], PORTS[right])
    returned, return_addresses = currents(calendar, verified["detour_appointments"]+verified["return_appointments"], PORTS[right])
    assert direct_addresses[-1] == return_addresses[-1] == PORTS[1-right]
    np.testing.assert_array_equal(direct.sum(axis=0), returned.sum(axis=0))
    initial = coulomb[:, PORTS[right]]
    direct_timed = read_timed_field(calendar, direct, direct_addresses, initial, boundary, curl)
    return_timed = read_timed_field(calendar, returned, return_addresses, initial, boundary, curl)
    static_curl = np.zeros_like(curl)
    direct_static = read_timed_field(calendar, direct, direct_addresses, initial, boundary, static_curl)
    return_static = read_timed_field(calendar, returned, return_addresses, initial, boundary, static_curl)
    check(direct_timed["field_gain"], 19/60)
    check(direct_static["field_gain"], 19/60)
    check(return_static["field_gain"], 19/60)
    check(direct_static["held_electric"], return_static["held_electric"])
    assert not direct_timed["work_above_one_unit"] and return_timed["work_above_one_unit"]
    exact = modular_difference(returned, direct, curl)
    separation = [float(np.linalg.norm(return_timed[key]-direct_timed[key]))
                  for key in ("held_electric", "held_face")]
    assert min(separation) > 1
    held_reader = LINK_INDEX[FIELD_READER]
    link_gap = return_timed["held_electric"][held_reader] - direct_timed["held_electric"][held_reader]
    assert abs(link_gap) > .02009
    return {"booked_path": verified, "net_link_increment": direct.sum(axis=0).tolist(),
            "timed_direct": direct_timed, "timed_return": return_timed,
            "held_electric_and_face_distance": separation, "exact_zero_start_difference": exact,
            "fixed_held_electric_link_difference": link_gap,
            "matched_static_work_control":
                herald(scalar, direct_static["work_above_one_unit"], return_static["work_above_one_unit"], right, rngs),
            "retained_timed_work_bit":
                herald(scalar, direct_timed["work_above_one_unit"], return_timed["work_above_one_unit"], right, rngs)}


def run():
    calendar, archive = archive_booking()
    axes, _, _, booking_record = booking()
    charge = charge_readout(axes[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1
    boundary, curl, _ = geometry(lean_labels(cell()))
    check(boundary @ curl.T, 0)
    curl_int = curl.astype(np.int64)
    check(curl_int, curl)
    assert STEP**2 * np.linalg.eigvalsh(curl.T @ curl)[-1] < 4
    coulomb = boundary.T @ np.linalg.solve(boundary @ boundary.T+np.ones((12, 12))/12, LOADS)
    check(boundary @ coulomb, LOADS)
    check(curl @ coulomb, 0)
    for source in PORTS:
        idle, addresses = currents(calendar, [], source)
        parked = read_timed_field(calendar, idle, addresses, coulomb[:, source], boundary, curl_int)
        check(parked["total_work"], 0)
        check(parked["held_electric"], coulomb[:, source])
        check(parked["held_face"], 0)
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, _ = ensemble(design)
    scalar, _ = scalar_records(trace, trace, (X+Y)/sqrt(2))
    frames = mark_frames(calendar)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    return clean({"archive": archive, "booking": booking_record, "charge_reference": charge,
                  "model_field_step": STEP, "work_mark_threshold": WORK_THRESHOLD, "fixed_field_reader": FIELD_READER,
                  "bank_seeds": SEEDS,
                  "shots_per_setting": SHOTS, "simultaneous_99_probability_radius": RADIUS,
                  "held_pairs": [panel(calendar, path, right, frames, axes, boundary, curl_int,
                                       coulomb, scalar, rngs) for path in detours() for right in (0, 1)]})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified timed field work and the held scalar work records.")

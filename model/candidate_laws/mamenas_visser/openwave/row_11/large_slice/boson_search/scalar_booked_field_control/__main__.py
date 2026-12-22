"""Match the timed return by driving the two faces incident to each booked seam."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Rational
from sympy.polys.matrices import DomainMatrix

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..charged_address_doublet.__main__ import clean
from ..collective_scalar_clock.__main__ import ensemble
from ..scalar_booked_return.__main__ import EARLY, HELD, PORTS, SEAMS, archive_booking, detours, mark_frames, route_receipt
from ..scalar_return_circulation.__main__ import scalar_records
from ..scalar_timed_field_return.__main__ import LOADS, PRIME, RADIUS, SHOTS, check, currents, herald
from ..vertex_or_transient.__main__ import verify
from ..weak_scalar_record.__main__ import X, Y
from ...lepton_search.direct_x_arrival import booking
from ...lepton_search.dressed_flux.__main__ import STEP, geometry
from ...lepton_search.electron_spin_charge import charge_readout


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
OPEN = (HELD, 12)
TOO_LATE = (HELD, 13)
SEEDS = (821951, 821959)


def response_columns(calendar, curl):
    """Book every exact impulse response as an integer numerator over a power of two."""
    size = len(SEAMS)
    identity = np.eye(size, dtype=int)
    after_left = np.vstack((4*identity, np.zeros_like(curl))).astype(object)
    after_right = np.vstack((-4*identity, curl)).astype(object)
    stiffness = 32*identity-curl.T@curl
    denominator = 4
    hold = {}
    controls = []
    for i in reversed(range(len(calendar))):
        day, appointment, pair, _ = calendar[i]
        if len(pair) == 2:
            link = SEAMS.index(pair)
            hold[i] = Matrix([Rational(-value, denominator) for value in after_right[:, link]])
            if (day, appointment) >= OPEN:
                incident = np.flatnonzero(curl[:, link])
                assert len(incident) == 2
                for face in reversed(incident):
                    change = -(after_right @ curl[face])
                    controls.append((i, int(face), Matrix([Rational(v, denominator) for v in change])))
        after_left, after_right = -16*after_right, 16*after_left + after_right@stiffness
        denominator *= 16
    return hold, list(reversed(controls))


def modulo(matrix):
    def reduce_entry(value):
        numerator, denominator = value.as_numer_denom()
        return (int(numerator) * pow(int(denominator), -1, PRIME)) % PRIME
    return np.array([[reduce_entry(value) for value in row] for row in matrix.tolist()], dtype=np.int64)


def pivots(matrix):
    """A pivot set over the prime field certifies a rational rank lower bound."""
    reduced = matrix.copy()
    indices = []
    for column in range(reduced.shape[1]):
        row = len(indices)
        remaining = np.flatnonzero(reduced[row:, column])
        if not len(remaining):
            continue
        pivot = row+remaining[0]
        reduced[[row, pivot]] = reduced[[pivot, row]]
        reduced[row] = (reduced[row] * pow(int(reduced[row, column]), -1, PRIME)) % PRIME
        reduced[row+1:] = (reduced[row+1:] - reduced[row+1:, column, None]*reduced[row]) % PRIME
        indices.append(column)
    return indices


def exact_corrector(boundary, curl, held, controls, targets):
    assert len(pivots(modulo(Matrix(boundary)))) == 11
    assert len(pivots(modulo(Matrix(curl)))) == 19
    np.testing.assert_array_equal(boundary @ curl.T, 0)
    admissible = Matrix.hstack(*(column for _, _, column in controls))
    after_delay = [i for i, (step, _, _) in enumerate(controls) if held[step][:2] >= TOO_LATE]
    allowed_mod = modulo(admissible)
    delayed = allowed_mod[:, after_delay]
    assert len(pivots(delayed)) == len(after_delay) == 36
    rows = pivots(allowed_mod.T)
    assert len(rows) == len(controls) == 38
    for column in modulo(targets).T:
        assert len(pivots(np.column_stack((delayed, column)))) == 37
    system = DomainMatrix.from_Matrix(admissible[rows, :])
    rhs = DomainMatrix.from_Matrix(targets[rows, :]).convert_to(system.domain)
    numerator, divisor = system.solve_den(rhs)
    controller = numerator.to_Matrix()/system.domain.to_sympy(divisor)
    assert admissible*controller == targets
    assert all(controller)
    return controller, rows


def measured_ledger(hops, circuit, addresses, initial, boundary, curl):
    previous, present = np.zeros(len(SEAMS)), -STEP*initial
    energy = start = initial @ initial / 2
    deposited, controlled = 0., 0.
    largest = energy
    source_meter, controller_meter = [], []
    for k, (move, pulse) in enumerate(zip(hops, circuit, strict=True)):
        future = 2*present-previous-STEP**2*(curl.T @ (curl @ present))-STEP*(move+pulse)
        after = (present-future)/STEP
        middle = (previous-future)/(2*STEP)
        hop_work, control_work = middle @ move, middle @ pulse
        deposited += hop_work
        controlled += control_work
        if move.any():
            source_meter.append((k, float(hop_work)))
        if pulse.any():
            controller_meter.append((k, float(control_work)))
        check(boundary @ after, LOADS[addresses[k+1]])
        updated = (after @ after + (curl @ present) @ (curl @ future))/2
        check(updated-energy, hop_work+control_work)
        largest = max(largest, updated)
        previous, present, energy = present, future, updated
    check(energy-start, deposited+controlled)
    return {"electric": after, "face": curl @ present, "net_work": energy-start,
            "source_hop_work": deposited, "separate_controller_work": controlled, "peak_field_energy": largest,
            "source_work_by_appointment_index": source_meter, "controller_work_by_appointment_index": controller_meter}


def itinerary(calendar, frames, axes, holds, path, right):
    booking_path = route_receipt(calendar, path, right, EARLY, frames, axes)
    direct, left = currents(calendar, [booking_path["direct_appointment"]], PORTS[right])
    detour, returned = currents(
        calendar, booking_path["detour_appointments"]+booking_path["return_appointments"], PORTS[right],
    )
    target = Matrix.zeros(next(iter(holds.values())).rows, 1)
    for i in np.flatnonzero((direct-detour).any(axis=1)):
        column, = np.flatnonzero(direct[i]-detour[i])
        target += int(direct[i, column]-detour[i, column])*holds[int(i)]
    return booking_path, direct, left, detour, returned, target


def run():
    calendar, archive = archive_booking()
    axes, _, _, record = booking()
    charge = charge_readout(axes[:, 0])
    assert charge["source_minus_clear_reference_coulomb_units"] == 1 and STEP == .25
    boundary, curl, _ = geometry(lean_labels(cell()))
    check(boundary, boundary.astype(int))
    check(curl, curl.astype(int))
    boundary, curl = boundary.astype(int), curl.astype(int)
    holds, controls = response_columns(calendar, curl)
    frames = mark_frames(calendar)
    routes = [(path, right) for path in detours() for right in (0, 1)]
    panels = [itinerary(calendar, frames, axes, holds, path, right) for path, right in routes]
    targets = Matrix.hstack(*(entry[-1] for entry in panels))
    controller, rows = exact_corrector(boundary, curl, calendar, controls, targets)
    coulomb = boundary.T @ np.linalg.solve(boundary @ boundary.T+np.ones((12, 12))/12, LOADS)
    design = json.loads((HERE.parent / "collective_scalar_clock" / "design.json").read_bytes())
    trace, _, _, _, _, _ = ensemble(design)
    scalar, _ = scalar_records(trace, trace, (X+Y)/np.sqrt(2))
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    comparisons = []
    for i, ((_, right), (route, direct, left, detour, returned, _)) in enumerate(zip(routes, panels, strict=True)):
        zero = np.zeros(direct.shape)
        source = coulomb[:, PORTS[right]]
        first = measured_ledger(direct, zero, left, source, boundary, curl)
        second = measured_ledger(detour, zero, returned, source, boundary, curl)
        amplitudes = [float(value) for value in controller[:, i]]
        corrections = zero.copy()
        for (j, face, _), amplitude in zip(controls, amplitudes, strict=True):
            corrections[j] += amplitude*curl[face]
        check(boundary @ corrections.T, 0)
        adjusted = measured_ledger(detour, corrections, returned, source, boundary, curl)
        check(adjusted["electric"], first["electric"])
        check(adjusted["face"], first["face"])
        check(adjusted["net_work"], first["net_work"])
        check(adjusted["source_hop_work"], second["source_hop_work"])
        assert adjusted["separate_controller_work"] < -1
        exact_amplitudes = "\n".join(str(value) for value in controller[:, i]).encode()
        matched_work = herald(scalar, bool(first["net_work"] > 1), bool(adjusted["net_work"] > 1), right, rngs)
        refund = herald(scalar, bool(first["separate_controller_work"] < -1),
                        bool(adjusted["separate_controller_work"] < -1), right, rngs)
        comparisons.append({"route": route, "held_direct": first, "uncorrected_return": second,
                            "matched_timed_return": adjusted, "face_pulse_amplitudes": amplitudes,
                            "exact_amplitudes_sha256": sha256(exact_amplitudes).hexdigest(),
                            "matched_field_and_net_work_herald": matched_work,
                            "retained_separate_controller_refund": refund})
    return clean({"archive": archive, "booking": record, "charge_reference": charge, "field_step": STEP,
                  "booked_control_calendar": [[i, calendar[i], face] for i, face, _ in controls],
                  "last_first_appointment": OPEN, "one_appointment_later": TOO_LATE, "rank_prime": PRIME,
                  "late_control_rank": 36, "late_rank_with_each_target": 37,
                  "exact_electric_and_face_pivot_rows": rows, "held_comparisons": comparisons,
                  "shots_per_setting": SHOTS, "simultaneous_99_probability_radius": RADIUS, "bank_seeds": SEEDS})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified exact latest-start face control and the separate refund record.")

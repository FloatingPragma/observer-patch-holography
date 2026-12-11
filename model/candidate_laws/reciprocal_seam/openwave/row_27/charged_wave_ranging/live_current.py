"""Forecast a second station while a tagged wave and a measured stock exchange coexist."""

import argparse
from fractions import Fraction
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from ...row_26.charged_area_survey import measure as survey
from .acquire import pinned_geometry

HERE = Path(__file__).resolve().parent
UNIT = survey.DIVISIONS
COPIES = 1024
# Signed fractions of the bank launching the unit electric loop. The other
# copies omit it. No launch, custody or source-side count enters the decoder.
EIGHTHS = (0, 5, 0, -3, 0, 8, 0, 0, -6, 0, 2, 0)
T = len(EIGHTHS)
OWNERS = (74, 74, 34, 34)
PORTS = (50, 101, 52, 53)
RECEIPT = HERE / "live-current.json"


def counters(field, signs):
    return np.rint(field[list(PORTS)] * signs[:, None] * UNIT).astype(np.int64)


def calibrate(step, initial, C, seam, face, signs, direction):
    """Three separate parked-material runs. Each records four outward ports."""
    E = np.repeat(initial[:, None], 3, axis=1).astype(float)
    E[seam, 1] += 3 * direction
    E[:, 2] += C[:, face]
    b = np.zeros((C.shape[1], 3))
    readings = []
    for _ in EIGHTHS:
        step.step(E, b)
        readings.append(counters(E, signs))
    return np.array(readings)


def acquire(step, initial, C, seam, face, signs, source, dwell):
    """Local measurement of the stock after each dwell selects its next word."""
    rng = np.random.default_rng(2026121127 + source)
    E = np.repeat(initial[:, None], COPIES, axis=1).astype(float)
    b = np.zeros((C.shape[1], COPIES))
    side10 = np.full(COPIES, source == 10)
    data, truth, gross = [], [], []
    for eighths in EIGHTHS:
        pilot = np.zeros(COPIES, dtype=int)
        subset = rng.permutation(COPIES)[: abs(eighths) * COPIES // 8]
        pilot[subset] = np.sign(eighths)
        E += C[:, face, None] * pilot
        jump = np.where(side10, 3, -3)
        detuning = ((E[seam] + jump) ** 2 - E[seam] ** 2) / 18
        frequency = np.hypot(1, detuning)
        p = (np.sin(dwell * frequency / 2) / frequency) ** 2
        crossed = rng.random(COPIES) < p
        current = np.sign(jump) * crossed
        E[seam] += 3 * current
        side10 ^= crossed
        step.step(E, b)
        data.append(counters(E, signs).sum(axis=1).tolist())
        truth.append([int(current.sum()), int(pilot.sum())])
        gross.append(int(crossed.sum()))
    return dict(port_totals=data, disclosed_net_counts=truth, material_crossings=gross)


def convolution(kernels, ports):
    """Rows are successive local reports. Columns are signed inputs by booking."""
    return sp.Matrix(2*T, 2*T, lambda i, j: (
        int(kernels[i//2-j//2, ports[i%2], j%2]) if i//2 >= j//2 else 0
    ))


def upper(value, places=10):
    return int(sp.ceiling(value * 10**places)) / 10**places


def decode_integer_inputs(kernels, local_totals, copies):
    """Bound each possible count pair using only the two receiving ports.

    The difference of two calibration readings errs by at most one division.
    A sum of N live readings minus N times the matching parked reading errs by
    at most N divisions. Past counts known exactly cost their L1 norm in total
    calibration error. Each of the two present signed counts lies in [-N,N].
    """
    impulse = [sp.Matrix(pair.tolist()) for pair in kernels]
    inverse = impulse[0].inv()
    sensitivity = inverse.applyfunc(abs) * sp.ones(2, 1)
    history = []
    bookings = []
    known_cost = 0
    for t, total in enumerate(local_totals):
        remainder = sp.Matrix(total.tolist())
        for earlier, counts in enumerate(history):
            remainder -= impulse[t - earlier] * counts
        estimate = inverse * remainder
        radii = (3 * copies + known_cost) * sensitivity
        intervals = [
            [max(-copies, int(sp.ceiling(x - r))), min(copies, int(sp.floor(x + r)))]
            for x, r in zip(estimate, radii, strict=True)
        ]
        bookings.append({
            "integer_bounds_stock_and_loop": intervals,
            "count_error_radii_upper": [upper(r) for r in radii],
        })
        if any(lo > hi for lo, hi in intervals):
            return {"status": "excluded", "bookings": bookings}
        if any(lo < hi for lo, hi in intervals):
            return {"status": "unresolved", "bookings": bookings}
        counts = sp.Matrix([lo for lo, _ in intervals])
        known_cost += sum(abs(c) for c in counts)
        if max(abs(x) for x in remainder - impulse[0] * counts) > copies + known_cost:
            return {"status": "excluded", "bookings": bookings}
        history.append(counts)
    # These are the only possible integer pairs. A native forward replay
    # checks existence and independently discloses the material and emit logs.
    return {"status": "unique_candidate", "bookings": bookings,
            "decoded_stock_and_loop": [[int(c) for c in counts] for counts in history]}


def custody_from_net(pairs, copies, starts_at_10):
    """Bounds from particle conservation on the booked 10--13 contact."""
    at_10 = copies if starts_at_10 else 0
    records = []
    for stock, _ in pairs:
        # If f copies go forward, f-stock copies return. Retain the stocks
        # that stay on either side. Gross transfers advance in steps of two.
        max_forward = min(at_10, copies - at_10 + stock)
        assert max(0, stock) <= max_forward
        at_10 -= stock
        records.append({
            "at_10_after": at_10,
            "gross_min_and_max_step_two": [abs(stock), 2 * max_forward - stock],
        })
    return records


def verify_forward(C, corners, initial, seam, face, signs, net_counts, port_totals, gain, copies):
    """Audit the disclosed input means by exact face circulations, without Stepper."""
    supports = [[(int(i), int(column[i])) for i in np.flatnonzero(column)] for column in C.T]
    weights = [gain * Fraction(2, 3 * int(n)) for n in corners]
    E = [Fraction(int(e)) for e in initial]
    q = [Fraction(0)] * len(supports)  # q = h b
    for (stock, pulse), ports in zip(net_counts, port_totals, strict=True):
        E[seam] += Fraction(3 * stock, copies)
        for i, sign in supports[face]:
            E[i] += Fraction(sign * pulse, copies)
        for f, loop in enumerate(supports):
            q[f] -= weights[f] * sum(sign * E[i] for i, sign in loop)
        for flux, loop in zip(q, supports, strict=True):
            for i, sign in loop:
                E[i] += sign * flux
        for edge, sign, total in zip(PORTS, signs, ports, strict=True):
            assert abs(int(sign) * E[edge] * UNIT - Fraction(int(total), copies)) <= Fraction(1, 2)


def audit_bank(references, direction, parked, data):
    """No pilot flags, transfer reports or held port enters either prediction."""
    cal = np.array(references)
    kernels = cal[:, :, 1:] - cal[:, :, :1]
    kernels[:, :, 0] *= direction
    A = convolution(kernels, (0, 1))
    B = convolution(kernels, (2, 3))
    # Check that the held owner has two independent port histories on
    # the impulse calibrations. Its degree-three cut constrains their sum
    # with a third port which does not enter the test.
    held_traces = sp.Matrix(kernels[:, 2:, :].transpose(1, 0, 2).reshape(2, -1))
    # First loop and second stock impulse responses. Each entry has at
    # most one division of error, including its parked subtraction.
    minor = held_traces[:, 1:3]
    minor_error = 2 + sum(abs(entry) for entry in minor)
    assert abs(minor.det()) > minor_error
    inverse = A.inv()
    transfer = B * inverse
    # Each individual raw report rounds within half a count. Removing the
    # parked record costs one count and each measured difference kernel one.
    # In booking t both input means lie in [-1,1], irrespective of feedback.
    budget = sp.Matrix([1 + 2*(i//2 + 1) for i in range(2*T)])
    input_radius = inverse.applyfunc(abs) * budget
    held_radius = budget + transfer.applyfunc(abs) * budget
    raw = np.array(data["port_totals"]) - COPIES * np.array(parked)
    lattice = decode_integer_inputs(kernels[:, :2], raw[:, :2], COPIES)
    own = sp.Matrix(raw[:, :2].ravel().tolist()) / COPIES
    recovered = inverse * own
    predicted = transfer * own
    # Open the independent station reports and the emit/stock records here.
    truth = sp.Matrix(np.array(data["disclosed_net_counts"]).ravel().tolist()) / COPIES
    held = sp.Matrix(raw[:, 2:].ravel().tolist()) / COPIES
    input_errors = [abs(x) for x in recovered - truth]
    residuals = [abs(x) for x in predicted - held]
    if lattice["status"] == "unique_candidate":
        pairs = lattice["decoded_stock_and_loop"]
        counts = sp.Matrix([value for pair in pairs for value in pair])
        errors = B * counts / COPIES - held
        # At time t only the prefix through that appointment can contribute.
        bound = 1
        for t, pair in enumerate(pairs):
            bound += sp.Rational(sum(abs(v) for v in pair), COPIES)
            assert all(abs(e) <= bound for e in errors[2*t:2*t+2])
        lattice["max_held_error_in_thirds"] = upper(max(abs(e) for e in errors)/UNIT)
        lattice["max_held_radius_in_thirds"] = upper(bound/UNIT)
        custody = custody_from_net(pairs, COPIES, direction == 1)
        for observed, record in zip(data["material_crossings"], custody, strict=True):
            low, high = record["gross_min_and_max_step_two"]
            assert low <= observed <= high and (observed - low) % 2 == 0
        lattice["custody_from_net"] = custody
    return {
        "integer_decoder": lattice,
        "held_port_minor_and_error_in_squared_divisions": [int(minor.det()), int(minor_error)],
        "first_booking_response_divisions": kernels[0].tolist(),
        "first_two_port_determinant_divisions_squared": int(A[:2, :2].det()),
        "max_input_error": upper(max(input_errors)),
        "max_input_radius": upper(max(input_radius)),
        "inputs_outside_bound": sum(1 for e, r in zip(input_errors, input_radius) if e > r),
        "max_held_error_in_thirds": upper(max(residuals)/UNIT),
        "max_held_radius_in_thirds": upper(max(held_radius)/UNIT),
        "held_reports_outside_bound": sum(1 for e, r in zip(residuals, held_radius) if e > r),
        "largest_held_excess_in_thirds": upper(max([0] + [e-r for e, r in zip(residuals, held_radius)])/UNIT),
        "predicted_held_mean_minus_parked_in_thirds": [
            [round(float(x / UNIT), 9) for x in predicted[t:t+2]] for t in range(0, 2*T, 2)
        ],
        "first_omitted_pilot_port50_mean_minus_parked_in_thirds": float(own[0]/UNIT),
    }


def run(ldc, archive):
    chart, C, D, seam, face, _, event, stepper = pinned_geometry(ldc, archive)
    signs = D[list(OWNERS), list(PORTS)]
    assert np.all(abs(signs) == 1) and (seam, face) == (18, 8)
    records = []
    for source in (10, 13):
        initial = survey.balanced_field(chart, D, seam)
        if source == 13:
            initial[seam] += 3
        native = stepper(chart)
        direction = 1 if source == 10 else -1
        references = calibrate(native, initial, C, seam, face, signs, direction)
        no_inputs = [(0, 0)] * T
        for column, impulse in enumerate(((0, 0), (direction, 0), (0, 1))):
            verify_forward(C, chart.area6, initial, seam, face, signs, [impulse] + no_inputs[1:],
                           references[:, :, column], Fraction(1), 1)
        altered = stepper(chart)
        # A uniform 12.5% increase of curl response preserves routing and
        # symmetry. Check the original strict stability condition on this arm.
        altered.area = altered.area * 8 / 9
        from light import admit_step
        altered.bound = admit_step(chart, altered.h, altered.area)
        altered.gain = altered.h / altered.area
        arms = {}
        for label, field, dwell in (
            ("native", native, math.pi),
            ("short_material_dwell", native, math.pi/2),
            ("uniform_changed_field", altered, math.pi),
        ):
            bank = acquire(field, initial, C, seam, face, signs, source, dwell)
            gain = Fraction(9, 8) if label == "uniform_changed_field" else Fraction(1)
            verify_forward(C, chart.area6, initial, seam, face, signs,
                           bank["disclosed_net_counts"], bank["port_totals"], gain, COPIES)
            # Remove each field's own parked background. Keep both impulse
            # responses frozen at the original material and field calibration.
            if label == "uniform_changed_field":
                parked = calibrate(field, initial, C, seam, face, signs, direction)[:, :, 0]
                verify_forward(C, chart.area6, initial, seam, face, signs, no_inputs, parked, gain, 1)
            else:
                parked = references[:, :, 0]
            audit = audit_bank(references, direction, parked, bank)
            if label == "uniform_changed_field":
                assert audit["held_reports_outside_bound"] > 0
                assert audit["integer_decoder"]["status"] == "excluded"
                assert len(audit["integer_decoder"]["bookings"]) == 1
            else:
                assert audit["inputs_outside_bound"] == audit["held_reports_outside_bound"] == 0
                assert audit["integer_decoder"]["status"] == "unique_candidate"
                assert audit["integer_decoder"]["decoded_stock_and_loop"] == bank["disclosed_net_counts"]
                assert 0 < audit["max_input_radius"] < 0.02
                assert abs(audit["first_omitted_pilot_port50_mean_minus_parked_in_thirds"]) > 0.1
            arms[label] = dict(**bank, matched_parked_divisions=parked.tolist(), audit=audit)
        records.append(dict(source=source, transfer_direction=direction,
                            reference_port_divisions=references.tolist(), banks=arms))
    return dict(source=event, copies_per_bank=COPIES, divisions_per_third=UNIT,
                receiver_owners=OWNERS, seam_indices=PORTS, calibration_order=["parked", "stock crosses to other side", "+1 face loop"],
                signed_launch_eighths=EIGHTHS, placements=records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, required=True)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(args.ldc, args.archive), indent=2) + "\n"
    if args.write:
        RECEIPT.write_text(result, encoding="utf-8")
    elif json.loads(RECEIPT.read_text(encoding="utf-8")) != json.loads(result):
        raise SystemExit("Live current replay differs from the deposited reader records")


if __name__ == "__main__":
    main()

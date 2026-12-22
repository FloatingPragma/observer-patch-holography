"""Compare phase and orbital energy after complete work refunds on two X routes."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .....observer_atlas.smart_batch.records import counts, radius
from ..persistent_x_loop.__main__ import archive_panels, lab
from ..shared_gauge_link.__main__ import dressed_exchange, exchange, ready
from ..x_extended_rod.__main__ import conserved_contact_rungs
from ..x_gauss_endpoint_ruler.__main__ import appointments, field_records, portal_rulers, read_store
from ..x_kinetic_range.__main__ import plain
from ..x_probe_work.__main__ import booked_turn, meter_hold, probe_clock_read
from ..x_return_ruler.__main__ import initial_stocks


OUT = Path(__file__).with_name("receipt.json")
EARLIER = Path(__file__).parent.parent / "x_gauss_endpoint_ruler" / "receipt.json"
ROUTES = ((8, 6, 10, 11), (8, 7, 10, 11))
HOLD = (10, 11)
TIMES = (0, 1, 4)
SEEDS = (111373, 111389)
STARTS = 2**26
APERTURE = 1 / 64
RUNGS = np.arange(-1, 2)
TOL = 2e-11


def service_bank(capture, day):
    tape = np.frombuffer(bytes.fromhex(capture[f"sign{day}"]), "u1").reshape(2, 33)[0, :30]
    return list(enumerate(map(int, tape)))


def followed_plus(incoming, agenda, operators):
    """Keep the same fixed parity string on both actual native booking routes."""
    material = initial_stocks(incoming, operators)
    original = material[8][3:].copy()
    permutation = dressed_exchange()
    weight = 1.
    for index, left, right in agenda:
        _, turn, generator = operators[index]
        if left == right:
            touched = lab.law.LABELLING[index]
            for port in touched:
                material[port] = turn @ material[port]
            if left in touched:
                original = turn[3:, 3:] @ original
            continue
        conserved_contact_rungs(turn, generator, permutation)
        state = ready(material[left], material[right])
        crossed = ((state + exchange(state, permutation)) / 2)[:3, 3:, 2]
        np.testing.assert_allclose(crossed, np.outer(material[right][:3], material[left][3:]) / 2,
                                   atol=TOL, rtol=0)
        weight *= float(np.linalg.norm(crossed)**2)
        material[left], material[right] = material[right], material[left]
    np.testing.assert_allclose(abs(np.vdot(original, material[11][3:]))**2, 1, atol=TOL, rtol=0)
    np.testing.assert_allclose(weight, APERTURE, atol=TOL, rtol=0)
    return material


def paths_and_stores(incoming, start, operators):
    geometry = portal_rulers()
    materials, fields = [], []
    for route in ROUTES:
        agenda = appointments(1, start, route)
        materials.append(followed_plus(incoming, agenda, operators))
        field = field_records(agenda, *geometry)
        assert read_store(field)["full_refund_accepted"]
        fields.append(field)
    first, second = fields
    for key in ("endpoint_displacement_squared", "reset_electric_snapshot", "base_field_energy"):
        assert first[key] == second[key]
    debit = [[entry["booked_field_energy"] - row["base_field_energy"] for entry in row["interim_ledger"]]
             for row in fields]
    assert debit[0][:2] == debit[1][:2] and debit[0][-1] != debit[1][-1]
    reserve = max(map(max, debit))
    levels = [[reserve - paid for paid in row] for row in debit]
    assert min(map(min, levels)) >= 0
    for row, field in zip(levels, fields, strict=True):
        for level, prefix in zip(row, field["interim_ledger"], strict=True):
            assert level + prefix["booked_field_energy"] == reserve + field["base_field_energy"]
        assert row[-1] + field["total_refundable_surplus"] == reserve
    trace = {"common_initial_and_refunded_store": str(reserve), "paid_store_by_route": [
        [str(level) for level in row] for row in levels
    ], "field_work_by_route": [[str(entry["midpoint_work"]) for entry in row["interim_ledger"]] for row in fields],
        "terminal_displacement_squared": str(first["endpoint_displacement_squared"]),
        "store_value_separation_at_third_crossing": str(abs(levels[1][-1] - levels[0][-1]))}
    return materials, levels, reserve, trace


def copy_operators(levels):
    """Supply an exact reversible store-to-record copy on the finite pointer menu."""
    labels = sorted(set(levels))
    count = len(labels)
    labels_from_pointer = {value: i for i, value in enumerate(labels)}
    inputs = np.arange(count**2).reshape(count, count)
    forward = np.asarray([np.roll(row, -i) for i, row in enumerate(inputs)]).ravel()
    assert sorted(forward) == list(range(count**2))
    inverse = np.argsort(forward)
    return labels_from_pointer, forward, inverse


def retained_pointer_overlap(levels, reserve, copy_step, undo=False):
    """Follow the copied work register through the terminal field refund."""
    if copy_step is None:
        return 1.
    menu, copy, inverse = copy_operators([reserve, *(entry for route in levels for entry in route)])
    size = len(menu)
    flags = []
    reads = [reserve, reserve] if copy_step == "refunded" else [route[copy_step] for route in levels]
    for store in reads:
        base = size * menu[store]
        word = copy[base]
        assert word // size == menu[store]
        if undo:
            # Retain the pointer reversibly. Before refund, undo its record
            # copy while the original store value is still available.
            word = inverse[word]
            assert word == base
        flags.append(word % size)
    return float(flags[0] == flags[1])


def native_hold(materials, hold, services):
    duration = np.linalg.matrix_power(hold, services)
    held = [list(path) for path in materials]
    for arm in held:
        for port in HOLD:
            arm[port] = duration @ arm[port]
    return held


def resolved_coefficients(materials, basis):
    left, right = materials
    bypass = np.prod([np.vdot(a, b) for i, (a, b) in enumerate(zip(left, right, strict=True)) if i != 11])
    amplitudes = np.asarray([basis.conj().T @ route[11][3:] for route in materials])
    populations = abs(amplitudes)**2
    cross = bypass * amplitudes[0].conj() * amplitudes[1]
    np.testing.assert_allclose(populations.sum(axis=1), 1, atol=TOL, rtol=0)
    return populations, cross


def outcomes(populations, cross, pointer, phase):
    """Read the signed path and the terminal X line together."""
    diagonal = populations.sum(axis=0) / 4
    interference = (phase * pointer * cross).real / 2
    result = np.array([diagonal + interference, diagonal - interference])
    assert result.min() >= -TOL
    np.testing.assert_allclose(result.sum(axis=0), populations.mean(axis=0), atol=TOL, rtol=0)
    return result


def record_phases(rng, settings):
    results = {}
    for name, laws in settings.items():
        reports = []
        for expected in laws:
            bank = counts(rng, np.r_[APERTURE * expected.ravel(), 1 - APERTURE], STARTS)
            joint = bank[:-1].reshape(expected.shape)
            kept = int(joint.sum())
            empirical = joint / kept
            error = radius(kept)
            np.testing.assert_array_less(abs(empirical - expected), error)
            contrast = float(empirical[0].sum() - empirical[1].sum())
            contrast_error = radius(kept, width=2)
            mean = float(empirical.sum(axis=0) @ RUNGS)
            mean_error = radius(kept, width=2)
            assert abs(mean) <= mean_error
            conditional = (joint @ RUNGS) / joint.sum(axis=1)
            conditional_errors = [radius(int(n), width=2) for n in joint.sum(axis=1)]
            reports.append({"arrival_counts_by_path_sign_and_X_rung": joint.tolist(), "refused": int(bank[-1]),
                            "phase_contrast": contrast, "phase_radius": contrast_error,
                            "pooled_X_rung": mean, "pooled_rung_radius": mean_error,
                            "X_rung_conditioned_on_path_sign": conditional, "conditional_rung_radii": conditional_errors})
        results[name] = reports
    ref = results["refunded_no_copy"][0]
    assert ref["phase_contrast"] - ref["phase_radius"] > .44
    parked = results["refunded_third_copy"]
    assert all(abs(row["phase_contrast"]) <= row["phase_radius"] for row in parked)
    # Both path-sign cohorts together have zero mean. Selecting a sign in
    # the joint sine read may give a nonzero internal line mean.
    sine = results["refunded_no_copy"][1]
    assert np.sign(sine["X_rung_conditioned_on_path_sign"][0]) == -np.sign(sine["X_rung_conditioned_on_path_sign"][1])
    assert np.all(abs(sine["X_rung_conditioned_on_path_sign"]) > sine["conditional_rung_radii"])
    return results


def pulse_controls(levels, reserve, populations, cross):
    vector_controls = {
        "refunded_no_copy": (1., 1),
        "refunded_first_copy": (retained_pointer_overlap(levels, reserve, 0), 1),
        "refunded_second_copy": (retained_pointer_overlap(levels, reserve, 1), 1),
        "refunded_third_copy": (retained_pointer_overlap(levels, reserve, 2), 1),
        "refunded_final_copy": (retained_pointer_overlap(levels, reserve, "refunded"), 1),
        "third_copy_reversed_before_refund": (retained_pointer_overlap(levels, reserve, 2, undo=True), 1),
        "refund_disabled_store_still_route_specific": (retained_pointer_overlap(levels, reserve, 2), 1),
        "refunded_quarter_phase": (1., 1j),
    }
    assert [item[0] for item in vector_controls.values()] == [1, 1, 1, 0, 1, 1, 0, 1]
    return {label: [outcomes(populations, cross, pointer, phase * seam) for seam in (1, -1j)]
            for label, (pointer, phase) in vector_controls.items()}


def run():
    panels, archive = archive_panels()
    day, _, incoming, visits = panels[0]
    assert day == 1
    prior = EARLIER.read_bytes()
    earlier = json.loads(prior)
    assert earlier["archive"] == archive
    capture = json.loads(lab.RECEIPT.read_bytes())["capture"]
    first = service_bank(capture, 1)
    operators = [booked_turn(pair, first) for pair in lab.law.LABELLING]
    materials, levels, reserve, trace = paths_and_stores(incoming, visits[0][0], operators)
    [prior_route] = [panel for panel in earlier["comparisons"] if panel["sweep"] == day
                     and tuple(panel["path"]) == ROUTES[0]]
    assert trace["field_work_by_route"][0] == [
        entry["midpoint_work"] for entry in prior_route["electric_and_magnetic_reads"]["interim_ledger"]
    ]
    byte, hold, generator = booked_turn(HOLD, service_bank(capture, 1000))
    meter_hold(hold, generator)
    energies, basis = np.linalg.eigh(generator[3:, 3:])
    gap = float(energies[-1])
    np.testing.assert_allclose(energies, gap * RUNGS, atol=TOL, rtol=0)
    populations, cross = resolved_coefficients(materials, basis)
    np.testing.assert_allclose(populations @ RUNGS, 0, atol=TOL, rtol=0)
    assert cross.sum().real > .45 and abs(cross.sum().imag) < TOL
    settings = {}
    for age in TIMES:
        held_populations, held_cross = resolved_coefficients(native_hold(materials, hold, age), basis)
        np.testing.assert_allclose(held_populations, populations, atol=TOL, rtol=0)
        np.testing.assert_allclose(held_cross, cross, atol=TOL, rtol=0)
        settings[str(age)] = pulse_controls(levels, reserve, held_populations, held_cross)
    banks = []
    clock = (byte, hold[3:, 3:], basis, gap)
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        banks.append({"clock": probe_clock_read(rng, clock),
                      "refunded_arrival_records_by_native_holds": {age: record_phases(rng, law)
                                                                 for age, law in settings.items()}})
    return plain({
        "archive": archive, "earlier_full_refund_sha256": sha256(prior).hexdigest(),
        "routes": ROUTES, "fixed_all_plus_X_gate_probability": APERTURE,
        "refund_and_pointer_levels": trace, "native_hold_seam": HOLD, "held_sweep_1000_byte": f"{byte:02x}",
        "native_hold_rung_work": 0, "X_gap_radians_per_booked_hold": gap,
        "same_arrival_phase_cross_terms_real_and_imaginary_by_X_rung": [cross.real, cross.imag],
        "arrival_X_rung_probabilities_by_route": populations,
        "starts_per_quadrature": STARTS, "seeds": SEEDS, "banks": banks,
    })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    if parser.parse_args().write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    elif json.loads(OUT.read_text()) != result:
        raise SystemExit("Held X refund and phase comparison differs from the receipt")
    print("Verified shared X refund, retained work custody and joint native phase/rung readouts.")


if __name__ == "__main__":
    main()

"""Use an independently clocked native cold bias to orient an ordinary sign read."""

import argparse
import gzip
import json
from itertools import product
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..lender_field_ledger import __main__ as ledger
from ..native_lender_calibration import __main__ as native

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (546239, 546257)
SCHEDULE = ("target", "none", "lender")
TOL = native.TOL
BIAS_STEPS = 4
CLOCK_STEPS = 3
CONTOUR_SHOTS = 2**24
AUXILIARIES = ((185, 6, (6, 8)), (1642, 7, (7, 10)), (185, 5, (0, 5)))
ODD_BIN = (0, 1, 1, 0)


def independent_clock(rng, rails, unitary):
    reference = []
    for sector, (basis, actual) in enumerate(rails):
        section = slice(sector * 3, (sector + 1) * 3)
        tuned = (
            basis.conj().T
            @ np.linalg.matrix_power(unitary[section, section], CLOCK_STEPS)
            @ basis
        )
        lines = tuned.diagonal()
        banks = [
            native.cold.phase_records(rng, a * b.conjugate(), CLOCK_STEPS)
            for a, b in zip(lines, lines[1:])
        ]
        estimate = sum(bank["signed_gap"] for bank in banks) / 2
        error = sum(bank["gap_radius"] for bank in banks) / 2
        assert abs(estimate - actual) <= error
        reference.append({"phase_banks": banks, "spacing": estimate, "radius": error})
    return reference


def hold(wave, turn, side, steps):
    operation = np.linalg.matrix_power(turn, steps)
    if side == "target":
        return operation @ wave
    if side == "lender":
        return wave @ operation.T
    if side == "common":
        return operation @ wave @ operation.T
    return wave


def final_sign_law(turns, frame, test, reference, retained=True, written=False):
    clear, marked = frame[:, 0], frame[:, 3]
    source = np.outer(clear, marked)
    output = np.zeros((2, 2))
    for first, turn in enumerate(turns):
        sign = 1 - 2 * first
        branch = native.after_offer(source, turn, sign, retained)
        after = hold(
            hold(branch, turns[1], "common" if test == "none" else test, 1),
            turns[1],
            reference,
            BIAS_STEPS,
        )
        if written:
            left = np.zeros_like(after)
            left[:3, 3:] = after[:3, 3:]
            alternatives = [left, after - left]
        else:
            alternatives = [after]
        for alternative in alternatives:
            for terminal, final_turn in enumerate(turns):
                compared = native.after_offer(
                    alternative, final_turn, 1 - 2 * terminal, True
                )
                output[first, terminal] += np.linalg.norm(compared) ** 2
    np.testing.assert_allclose(output.sum(), 1, atol=TOL, rtol=0)
    return output


def same_sign(bank):
    return float(np.trace(bank)) / np.sum(bank)


def scan(rng, params, clock):
    _, rails, turns, frame = params
    native_gap = rails[0][1] - rails[1][1]
    clock_gap = clock[0]["spacing"] - clock[1]["spacing"]
    clock_error = clock[0]["radius"] + clock[1]["radius"]
    reference_sine = np.sin(BIAS_STEPS * clock_gap)
    reference_error = BIAS_STEPS * clock_error
    radius_counts = radius(native.SHOTS)
    books = {}
    for name, retain, copy, biased in (
        ("handed_native_sign", True, False, True),
        ("unbiased_native_sign", True, False, False),
        ("written_address", True, True, True),
        ("ordinary_first", False, False, True),
    ):
        signs = {}
        for test in SCHEDULE:
            arms = ("target", "lender") if biased else ("none",)
            laws = [
                final_sign_law(turns, frame, test, ref, retain, copy) for ref in arms
            ]
            samples = [counts(rng, law, native.SHOTS) for law in laws]
            row = {
                "reference_holds": arms,
                "first_and_last_sign_counts": [bank.tolist() for bank in samples],
                "same_sign_frequency": [same_sign(bank) for bank in samples],
            }
            if biased:
                odd = row["same_sign_frequency"][1] - row["same_sign_frequency"][0]
                expected = same_sign(laws[1]) - same_sign(laws[0])
                assert abs(odd - expected) <= 2 * radius_counts
                row["odd_sign_probability"] = odd
                even = sum(row["same_sign_frequency"]) / 2
                row["even_sign_probability"] = even
                row["odd_count_radius"] = 2 * radius_counts
                if name == "handed_native_sign" and abs(native_gap) > TOL:
                    sine = odd / reference_sine
                    base_error = (2 * radius_counts + abs(sine) * reference_error) / (
                        reference_sine - reference_error
                    )
                    derivative = np.sqrt(1 - min(1, abs(sine) + base_error) ** 2)
                    gap_error = base_error / derivative
                    signed_gap = np.arcsin(sine)
                    exact = {"target": native_gap, "lender": -native_gap, "none": 0}[
                        test
                    ]
                    assert abs(signed_gap - exact) <= gap_error
                    row.update(
                        {
                            "oriented_link_energy": float(signed_gap),
                            "energy_radius": float(gap_error),
                        }
                    )
                    if test != "none":
                        assert abs(signed_gap) > gap_error
                if name != "handed_native_sign" or abs(native_gap) <= TOL:
                    assert abs(expected) <= TOL
            signs[test] = row
        if not biased:
            plus = final_sign_law(turns, frame, "target", "none")
            minus = final_sign_law(turns, frame, "lender", "none")
            np.testing.assert_allclose(plus, minus, atol=TOL, rtol=0)
        books[name] = signs
    return books


def on_port(wave, turn, site):
    return np.moveaxis(np.tensordot(turn, wave, axes=(1, site)), 0, site)


def retained_contact(wave, a, b, turns, sign):
    selected = (wave + (1 - 2 * sign) * np.swapaxes(wave, a, b)) / 2
    return on_port(on_port(selected, turns[sign], a), turns[sign], b)


def contour_law(gateway, local, ray, location, copied, conjugated=False):
    _, _, live_turns, frame = gateway
    _, _, reference_turns, _ = local
    source = np.einsum("i,j,k->ijk", frame[:, 0], frame[:, 3], ray)
    if conjugated:
        source = source.conj()
    bookings = np.zeros((2, 2, 2, 2))
    for s, reference_a, reference_b, end in product(range(2), repeat=4):
        split = retained_contact(source, 0, 1, live_turns, s)
        # The positive and negative test phases come from the calibrated
        # link hold. Every following pickup operation is a registered comparison.
        held = on_port(split, live_turns[1], location)
        if copied:
            first = np.zeros_like(held)
            first[:3] = held[:3]
            alternatives = [first, held - first]
        else:
            alternatives = [held]
        for wave in alternatives:
            enrolled = retained_contact(wave, 0, 2, reference_turns, reference_a)
            booked = retained_contact(enrolled, 0, 2, reference_turns, reference_b)
            read = retained_contact(booked, 0, 1, live_turns, end)
            bookings[s, reference_a, reference_b, end] += np.linalg.norm(read) ** 2
    np.testing.assert_allclose(bookings.sum(), 1, atol=TOL, rtol=0)
    return bookings


def ancillary_contour(rng, gateway, address, excerpts):
    owner, site, edge = address
    excerpt = excerpts[str(owner)]
    word = int.from_bytes(
        bytes.fromhex(excerpt["cell_bytes_hex"]["internal"])[:2], "little"
    )
    assert (word >> site) & 1 == 0
    actual = native.gateway.material(excerpt, site, 0)
    local = native.apparatus(edge)
    _, rails, turns, frame = local
    reference_clock = independent_clock(rng, rails, turns[1])
    herald_probability = abs(np.vdot(frame[:3, 0], actual)) ** 2
    heralded = counts(rng, [1 - herald_probability, herald_probability], CONTOUR_SHOTS)
    tests = {}
    for name, ray, copied in (
        ("archive_cold_reference", frame[:, 0], False),
        ("opposite_clock_rail", frame[:, 2], False),
        ("intermediate_address", frame[:, 0], True),
    ):
        laws = [contour_law(gateway, local, ray, k, copied) for k in (0, 1)]
        for k, law in enumerate(laws):
            # The aperture reads relative chirality. Conjugating the
            # two travelling stocks and its reference preserves all signs.
            np.testing.assert_allclose(
                law,
                contour_law(gateway, local, ray, k, copied, conjugated=True),
                atol=TOL,
                rtol=0,
            )
        banks = [counts(rng, law, CONTOUR_SHOTS) for law in laws]
        difference = (banks[0][ODD_BIN] - banks[1][ODD_BIN]) / CONTOUR_SHOTS
        error = 2 * radius(CONTOUR_SHOTS)
        expected = laws[0][ODD_BIN] - laws[1][ODD_BIN]
        assert abs(difference - expected) <= error
        nondegenerate = gateway[1][0][1] > TOL
        if name == "archive_cold_reference" and nondegenerate:
            assert difference > error
        if copied or not nondegenerate:
            np.testing.assert_allclose(*laws, atol=TOL, rtol=0)
        tests[name] = {
            "joint_sign_banks": [bank.tolist() for bank in banks],
            "target_minus_lender_in_fixed_sign_bin": float(difference),
            "radius": error,
            "predicted_odd_bin": float(expected),
        }
    return {
        "address": [owner, site],
        "local_contact": edge,
        "actual_clear_orbital_cold_heralds": heralded.tolist(),
        "calibrated_reference_clocks": reference_clock,
        "comparisons": tests,
    }


def cold_energies(params, schedule):
    generator, _, _, frame = params
    cold = np.column_stack(
        (np.kron(frame[:, 0], frame[:, 3]), np.kron(frame[:, 3], frame[:, 0]))
    )
    h_target = np.kron(generator, np.eye(6))
    h_lender = np.kron(np.eye(6), generator)
    h = {"target": h_target, "lender": h_lender, "none": h_target + h_lender}[schedule]
    shelf = cold.conj().T @ h @ cold
    np.testing.assert_allclose(shelf, np.diag(shelf.diagonal()), atol=TOL, rtol=0)
    swap = np.array([[0, 1], [1, 0]])
    commute_residual = float(np.linalg.norm(swap @ shelf - shelf @ swap, ord=2))
    change = float(np.diff(shelf.diagonal().real)[0])
    np.testing.assert_allclose(commute_residual, abs(change), atol=TOL, rtol=0)
    return shelf.diagonal().real, commute_residual


def meter_work(rng, at_entry, at_cut, populations, settings, schedule):
    lanes = [cold_energies(param, schedule) for param in settings]
    energies = np.asarray([column for column, _ in lanes]).T
    initial = np.zeros(2, dtype=int)
    tested = []
    for a, b in zip(*np.nonzero(populations), strict=True):
        status = np.array([a, b])
        held = (status > 0).astype(int)
        terminal = (status == 1).astype(int)
        observed_states = np.array([initial, held, terminal])
        exact = energies[observed_states, np.arange(2)]
        holds = ledger.quote(rng, exact, 2)
        # The energy analyzer reads the selected native generator. The
        # independent phase receiver never uses the marked address.
        work = ledger.quote(rng, np.diff(exact, axis=0), 2)
        terminal_readout = ledger.quote(rng, exact[-1] - exact[0], 2)
        phase_midpoint = np.array(
            [
                (x["oriented_link_energy"] + y["oriented_link_energy"]) / 2
                for x, y in zip(at_entry, at_cut, strict=True)
            ]
        )
        field_error = np.array(
            [
                (x["energy_radius"] + y["energy_radius"]) / 2
                for x, y in zip(at_entry, at_cut, strict=True)
            ]
        )
        directed = np.diff(observed_states, axis=0)
        expected_midpoint = directed * phase_midpoint
        estimate = np.asarray(work["estimate"])
        assert np.all(
            abs(expected_midpoint - estimate)
            <= work["radius"] + abs(directed) * field_error
        )
        assert np.all(
            abs(estimate - np.diff(holds["estimate"], axis=0))
            <= work["radius"] + 2 * holds["radius"]
        )
        assert np.all(
            abs(np.sum(estimate, axis=0) - terminal_readout["estimate"])
            <= 2 * work["radius"] + terminal_readout["radius"]
        )
        tested.append(
            {
                "native_status": status.tolist(),
                "starts": int(populations[a, b]),
                "native_directed_current": directed.tolist(),
                "midpoint_from_sign_phase": expected_midpoint.tolist(),
                "controllable_generator_energy": holds,
                "work": work,
                "outstanding_work": terminal_readout,
            }
        )
    net = (
        sum(row["starts"] * sum(row["outstanding_work"]["estimate"]) for row in tested)
        / native.SHOTS
    )
    n_outstanding = sum(row["starts"] * row["native_status"].count(1) for row in tested)
    return {
        "trials": tested,
        "net_work_per_start": net,
        "unrefunded_local_charges": n_outstanding,
        "swap_generator_commutator_norm": [norm for _, norm in lanes],
    }


def acquire(archive):
    saved = json.loads(gzip.decompress(native.RECEIPT.read_bytes()))
    excerpts, _, inputs = native.enroll(archive, saved)
    assert excerpts == saved["archive_excerpts"]
    settings = [native.apparatus(edge) for edge, _, _ in inputs]
    stations = []
    for seed, archived in zip(SEEDS, saved["stations"], strict=True):
        rng = np.random.default_rng(seed)
        calibration = [
            independent_clock(rng, param[1], param[2][1]) for param in settings
        ]
        before, after = (
            [
                scan(rng, param, clock)
                for param, clock in zip(settings, calibration, strict=True)
            ]
            for _ in range(2)
        )
        work = {}
        for arm, lots in archived["four_lot_native_work"].items():
            if arm == "retained":
                # Booked cold work requires the same cold line in both
                # input stocks. Keep the ordinary arms' refusal schedules
                # as controls and apply the same explicitly cold fixture.
                continue
            work[arm] = {}
            for schedule in SCHEDULE:
                at_entry = [row["handed_native_sign"][schedule] for row in before[:2]]
                at_cut = [row["handed_native_sign"][schedule] for row in after[:2]]
                work[arm][schedule] = {
                    label: meter_work(
                        rng,
                        at_entry,
                        at_cut,
                        ledger.routed_population(row),
                        settings[:2],
                        schedule,
                    )
                    for label, row in lots.items()
                }
        connected = {
            mode: {
                schedule: (
                    lots["11"]["net_work_per_start"]
                    - lots["10"]["net_work_per_start"]
                    - lots["01"]["net_work_per_start"]
                    + lots["00"]["net_work_per_start"]
                )
                for schedule, lots in operation.items()
            }
            for mode, operation in work.items()
        }
        assert max(abs(param[1][0][1] - param[1][1][1]) for param in settings) < 0.191
        connected_radius = 4 * (
            8 * radius(ledger.cycle.SHOTS) + 2 * 0.191 * radius(native.SHOTS)
        )
        assert all(
            abs(point) <= connected_radius
            for arm in connected.values()
            for point in arm.values()
        )

        aperture_rng = np.random.default_rng(seed + 1)
        aperture = [
            ancillary_contour(aperture_rng, param, auxiliary, excerpts)
            for param, auxiliary in zip(settings, AUXILIARIES, strict=True)
        ]
        stations.append(
            {
                "seed": seed,
                "independent_sector_native_clocks": calibration,
                "before_sign_banks": before,
                "held_sign_banks": after,
                "forward_and_refund_work": work,
                "connected_outstanding_work": {
                    "contrasts": connected,
                    "radius": connected_radius,
                },
                "independent_native_contact_aperture": aperture,
            }
        )
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "native_loan_receipt_sha256": digest(native.RECEIPT),
        "bias_turns": BIAS_STEPS,
        "independent_clock_turns": CLOCK_STEPS,
        "stations": stations,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.archive:
        parser.error("--write requires the archived sphere")
    result = acquire(args.archive)
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(RECEIPT.read_bytes()) != data:
        raise SystemExit("Native handed-field replay differs from the receipt")
    for lab in result["stations"]:
        print(
            "Handed sign",
            [
                [
                    (arm.get("oriented_link_energy"), arm.get("energy_radius"))
                    for arm in gate["handed_native_sign"].values()
                ]
                for gate in lab["before_sign_banks"]
            ],
        )
        for mode, schedules in lab["forward_and_refund_work"].items():
            print(
                mode,
                [
                    (
                        key,
                        rounds["11"]["net_work_per_start"],
                        rounds["11"]["unrefunded_local_charges"],
                    )
                    for key, rounds in schedules.items()
                ],
            )


if __name__ == "__main__":
    main()

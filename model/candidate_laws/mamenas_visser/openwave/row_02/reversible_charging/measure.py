"""Read reversible charging on the archived reference seam and a bridge control."""

import argparse
import json
from itertools import product
from math import exp, log
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..pair_removal_spectroscopy import native_reference as native

HERE = Path(__file__).resolve().parent
SHOTS = 2**20
SEEDS = (401291, 401293)
LEVELS = 5
TEMPERATURES = (0.9, 1.7)
CONTROLS = {
    "matched": ((1, 1), (0.7, 0.7)),
    "pair": ((1, 2), (1.4, 1.4)),
    "activity_only": ((1, 1), (1.4, 0.7)),
    "cut": ((0, 0), (0.7, 0.7)),
}


def native_contact(wave, turn, retained):
    for sign in (1, -1):
        branch = native.project_sign(wave, 0, 1, sign)
        carried = branch if retained else np.sqrt(native.normsq(branch)) * wave
        yield tuple(
            (turn @ carried @ turn.T) * (native.MARKED[None, :] == received)
            for received in (0, 1)
        )


def material_law(wave, turn, direction, held, retained, phase=0):
    inventory = native.TOTAL + held
    offset = np.exp(-1j * phase * inventory * (inventory - 1) / 2)
    first = np.zeros((2, 2, 2, 2))
    second = np.zeros((2, 2, 2, 2, 2))
    for sign, key_reads in enumerate(native_contact(wave, turn, retained)):
        for received, branch in enumerate(key_reads):
            branch = branch * offset
            for source, spectator in product(range(2), repeat=2):
                parts = branch[native.MARKED == source]
                if spectator == held:
                    first[sign, source, received, spectator] = native.normsq(parts)
            if received != 1 - direction:
                continue
            for last_sign, final_reads in enumerate(
                native_contact(branch, turn, retained)
            ):
                for final, retained_branch in enumerate(final_reads):
                    retained_branch = retained_branch * offset
                    for source in range(2):
                        second[sign, last_sign, source, final, held] = native.normsq(
                            retained_branch[native.MARKED == source]
                        )
    np.testing.assert_allclose(first.sum(), 1, atol=1e-13)
    np.testing.assert_allclose(second.sum(), 0.5 if retained else 0, atol=1e-13)
    return first, second


def native_records(rng, prepared):
    mark, reference, witness, dwell = prepared
    records = []
    archive = native.archive.lab.sim
    for direction, held, retained, setting in product(
        range(2), range(2), (True, False), range(9)
    ):
        wave = np.outer(mark, reference)
        if direction:
            wave = wave.T
        turn = archive.rotation(native.RESERVOIR, native.SOURCE, setting)
        first, second = material_law(wave, turn, direction, held, retained)
        shifted = material_law(
            wave, turn, direction, held, retained, native.CONTROL_PHASE
        )
        for recorded, changed in zip((first, second), shifted, strict=True):
            np.testing.assert_allclose(recorded, changed, atol=2e-13)
        charged = first[:, :, 1 - direction, :].sum()
        np.testing.assert_allclose(charged, 0.5 if retained else 0, atol=1e-13)
        success_reference = second[:, :, :, direction, :].sum()
        np.testing.assert_allclose(
            success_reference, 0.25 if retained else 0, atol=1e-13
        )

        # Terminal spectator, source and reference must sum to one plus the held mark.
        occupation = np.indices((2, 2, 2)).sum(axis=0)
        for law in (first, second):
            np.testing.assert_allclose(law[..., occupation != 1 + held], 0)
        start_total = counts(rng, first, SHOTS)
        moved = int(start_total[:, :, 1 - direction, :].sum())
        # Draw post-load bookings separately on the conditional first-sign branches,
        # keeping the first sign and exact denominators from the first read.
        return_counts = np.zeros_like(second, dtype=np.int64)
        for sign, n in enumerate(start_total[:, :, 1 - direction, :].sum(axis=(1, 2))):
            if n:
                p = second[sign]
                return_counts[sign] = counts(rng, p / p.sum(), int(n))
        assert return_counts.sum() == moved
        recovered = int(return_counts[:, :, :, direction, :].sum())
        assert abs(moved / SHOTS - charged) <= radius(SHOTS)
        assert abs(recovered / SHOTS - success_reference) <= radius(SHOTS)
        records.append(
            dict(
                direction=direction,
                background=held,
                retained=retained,
                posted_negatives=setting,
                initial_booking=start_total.tolist(),
                recovery_booking=return_counts.tolist(),
            )
        )

    fringes = {}
    for mode in ("registered", "inventory_offset", "source_sensitive"):
        p = native.sign_probabilities(mark, reference, witness, dwell, 3, 1, mode)
        fringes[mode] = p
    np.testing.assert_allclose(
        fringes["registered"], fringes["inventory_offset"], atol=2e-13
    )
    banks = {mode: counts(rng, p, SHOTS).tolist() for mode, p in fringes.items()}
    (old, e_old), (offset, e_offset), (address, e_address) = (
        native.compare(np.asarray(row)) for row in banks.values()
    )
    assert abs(old - offset) < e_old + e_offset
    assert old - address > e_old + e_address
    return dict(
        contacts=records,
        held_three_visit_fringe=banks,
        return_rays=return_rays(rng, mark, reference),
    )


def return_rays(rng, mark, clear):
    """Compare source-ray recovery after ordinary turns with an inverse fixture."""
    original = np.outer(mark, clear)
    output = {}
    for setting in range(9):
        turn = native.archive.lab.sim.rotation(native.RESERVOIR, native.SOURCE, setting)
        panels = {}
        for name, recovery_turn in (("repeated", turn), ("inverse", turn.conj().T)):
            fidelity = 0.0
            for outgoing in native_contact(original, turn, True):
                for incoming in native_contact(outgoing[1], recovery_turn, True):
                    fidelity += abs(np.vdot(original, incoming[0])) ** 2
            if name == "inverse":
                np.testing.assert_allclose(fidelity, 0.25, atol=1e-13)
            # First address stays, then second address stays, then either ray
            # comparison on the double-transfer branch.
            probabilities = [0.5, 0.25, max(0.0, 0.25 - fidelity), fidelity]
            panels[name] = counts(rng, probabilities, SHOTS).tolist()
        output[setting] = panels
    return output


def ratio_interval(bank, num, den):
    p = np.asarray(bank) / np.sum(bank)
    epsilon = radius(np.sum(bank))
    assert min(p[num], p[den]) > epsilon
    return (p[num] - epsilon) / (p[den] + epsilon), (p[num] + epsilon) / (
        p[den] - epsilon
    )


def bridge_bank(rng, thermal, switch, shift, direction, held):
    """Read both ends of a finite transposition, including all inactive inputs."""
    records = []
    for k, s in product(range(LEVELS), range(2)):
        step = 1 - 2 * direction
        new_k = k - step * shift
        moves = shift > 0 and s == 1 - direction and 0 <= new_k < LEVELS
        # The forward output and reverse input are the identical battery/controller word.
        final = (1 - direction, new_k, 1 - s) if moves else (direction, k, s)
        records.append(
            dict(
                before=[direction, k, s, held],
                after=[*final, held],
                moved=moves,
                p=thermal[k] * switch[s],
            )
        )
    draws = counts(rng, [event.pop("p") for event in records], SHOTS)
    return [dict(event, count=int(n)) for event, n in zip(records, draws, strict=True)]


def difference(first, second):
    return [second[0] - first[1], second[1] - first[0]]


def bound_rates(banks, thermometer, activity, gap, switch_gap):
    """Compare held transition rates and signed work using independent calibrations."""
    rates, work = {}, {}
    thermal = [-log(thermometer[1]), -log(thermometer[0])]
    g_lo, g_hi = gap
    s_lo, s_hi = switch_gap
    beta = [thermal[0] / g_hi, thermal[1] / g_lo]
    for background, directions in enumerate(banks):
        forward, reverse = [
            sum(e["count"] for e in panel if e["moved"]) for panel in directions
        ]
        if not forward and not reverse:
            return None
        eps = radius(SHOTS)
        f, r = forward / SHOTS, reverse / SHOTS
        assert min(f, r) > eps
        rr = [(f - eps) / (r + eps), (f + eps) / (r - eps)]
        a_lo, a_hi = activity[background]
        log_interval = [-log(rr[1] / a_lo), -log(rr[0] / a_hi)]
        rates[background] = dict(
            raw=[log(rr[0]), log(rr[1])],
            corrected_dimensionless=log_interval,
        )
        # The net debit is recovered independently from the pointer words in both
        # directions. Each reverse event must credit back the same work.
        debits = set()
        for direction, panel in enumerate(directions):
            for e in panel:
                if e["moved"] and e["count"]:
                    before, after = e["before"], e["after"]
                    step = 1 - 2 * direction
                    debits.add(
                        (step * (before[1] - after[1]), step * (before[2] - after[2]))
                    )
        ((battery, controller),) = debits
        assert battery >= 1 and controller == 1
        work[background] = [
            battery * g_lo + controller * s_lo,
            battery * g_hi + controller * s_hi,
        ]
    log_diff = difference(*(rates[b]["corrected_dimensionless"] for b in (0, 1)))
    raw_diff = difference(*([-rates[b]["raw"][1], -rates[b]["raw"][0]] for b in (0, 1)))
    from_rates = [x / y for x, y in product(log_diff, beta)]
    direct = difference(work[0], work[1])
    inferred = [min(from_rates), max(from_rates)]
    assert inferred[0] <= direct[1] and direct[0] <= inferred[1]
    return dict(
        rate_connected_work=inferred,
        debit_connected_work=direct,
        raw_dimensionless_cost_difference=raw_diff,
        cost_by_background=work,
    )


def fixture_records(rng, gap, switch_gap, clocks):
    records = {}
    for name, (steps, activities) in CONTROLS.items():
        arms = []
        for beta in TEMPERATURES:
            weights = np.exp(-beta * gap * np.arange(LEVELS))
            thermal = weights / weights.sum()
            thermometer = counts(rng, thermal, SHOTS)
            activity_counts, banks = [], []
            for held, (shift, a) in enumerate(zip(steps, activities, strict=True)):
                switch = np.array([1, a]) / (1 + a)
                activity_counts.append(counts(rng, switch, SHOTS))
                banks.append(
                    [bridge_bank(rng, thermal, switch, shift, d, held) for d in (0, 1)]
                )
                if shift:
                    charge, discharge = (
                        sum(e["count"] for e in bank if e["moved"]) / SHOTS
                        for bank in banks[-1]
                    )
                    np.testing.assert_allclose(
                        charge / discharge, a * exp(-beta * gap * shift), rtol=0.03
                    )
            result = bound_rates(
                banks,
                ratio_interval(thermometer, 1, 0),
                [ratio_interval(bank, 1, 0) for bank in activity_counts],
                clocks["battery"]["interval"],
                clocks["controller"]["interval"],
            )
            target = (steps[1] - steps[0]) * gap
            if name == "cut":
                assert result is None
            else:
                assert (
                    result["rate_connected_work"][0]
                    <= target
                    <= result["rate_connected_work"][1]
                )
                assert (
                    result["debit_connected_work"][0]
                    <= target
                    <= result["debit_connected_work"][1]
                )
                if name == "activity_only":
                    assert result["raw_dimensionless_cost_difference"][0] > 0
                if name == "pair":
                    assert result["rate_connected_work"][0] > 0
            arms.append(
                dict(
                    inverse_temperature=beta,
                    parked_thermometer=thermometer.tolist(),
                    parked_controller=[bank.tolist() for bank in activity_counts],
                    transition_records=banks,
                    comparison=result,
                )
            )
        records[name] = arms
    return records


def acquire():
    mark, reference, witness, turn, clear, marked, _, source_hash = native.enroll()
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        clocks = dict(
            battery=native.clock(rng, clear), controller=native.clock(rng, marked)
        )
        stations.append(
            dict(
                seed=seed,
                clock_banks=clocks,
                native=native_records(rng, (mark, reference, witness, turn)),
                supplied=fixture_records(rng, clear, marked, clocks),
            )
        )
    return dict(
        protocol_sha256=digest(HERE / "DESIGN.md"),
        source_archive_sha256=source_hash,
        source_core_row=6396870,
        source_port=native.SOURCE,
        receiver_port=native.RESERVOIR,
        background_port=native.WITNESS,
        starts_per_bank=SHOTS,
        native_first_axis_order=["plus_minus", "source", "receiver", "spectator"],
        native_return_axis_order=[
            "first_sign",
            "return_sign",
            "source",
            "receiver",
            "spectator",
        ],
        bridge_word_order=["receiver", "battery", "controller", "spectator"],
        return_ray_outcome_order=[
            "first_stay",
            "second_stay",
            "joint_ray_miss",
            "joint_ray_match",
        ],
        stations=stations,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "records.json"
    payload = json.dumps(acquire(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        receipt.write_text(payload)
    elif json.loads(receipt.read_text()) != json.loads(payload):
        raise SystemExit("The bidirectional charging records differ.")
    print(
        "Verified bidirectional charging, return counts, thermal controls and work debits."
    )


if __name__ == "__main__":
    main()

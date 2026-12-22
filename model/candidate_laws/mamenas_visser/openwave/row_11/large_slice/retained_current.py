"""Prepared retained-SWAP comparisons with a native rotation hand and coherent auxiliary return.

All material and logical labels stay in physical triplet zero. The joint
standards, herald routing and prepared source are additional instruments.
None of their new clicks is part of the original 10M formation history.
"""

import argparse
from functools import cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space

from model.candidate_laws.mamenas_visser import candidate as law
from ...observer_metrology.mediated_exchange import instrument
from ...row_31.spectral_audit.source_check import chart_rotations

RESULT = Path(__file__).with_name("retained-current.json")


@cache
def self_bank_ready_probability():
    """The fresh AA and MM pairs use four independent unkeyed copies."""
    keys = chart_rotations()  # Checks the tetrahedral twirl on every matrix unit.
    # Tensoring the matrix-unit identity with any spectator leaves its marginal
    # intact, even when the continuing data stock is entangled with that spectator.
    entangled = np.diag([1, 2j, -3]).ravel() / np.sqrt(14)
    density = np.outer(entangled, entangled.conj())
    spectator = np.trace(density.reshape(3, 3, 3, 3), axis1=0, axis2=2)
    lifts = [np.kron(g, np.eye(3)) for g in keys]
    unkeyed = sum(g @ density @ g.T for g in lifts) / len(keys)
    tracial = np.eye(3) / 3
    np.testing.assert_allclose(unkeyed, np.kron(tracial, spectator), atol=1e-14)
    # The live data and mediator instead share a key. Their SWAP sign is
    # invariant; the return analyzer uses that key and the output frame is
    # decoded before its next booking. The self copies and keys are fresh.
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    for g in keys:
        mask = np.kron(g, g)
        np.testing.assert_array_equal(swap @ mask, mask @ swap)
    negative = np.trace(np.kron(tracial, tracial) @ ((np.eye(9) - swap) / 2))
    np.testing.assert_allclose(negative, 1 / 3, atol=1e-15)
    return 1 / 9


def ray_frame(ray):
    """Complete the calibrated reference ray to an orthonormal triplet."""
    ray = np.asarray(ray, complex) / np.linalg.norm(ray)
    return np.column_stack([ray, null_space(ray.conj()[None, :])])


def returned_comparison(frames, hand):
    """Apply live SWAP projectors to every input column before contracting the return."""
    axial, circular, turn, _ = hand
    count = len(frames)
    dimension = 3**count
    identity = np.eye(dimension)
    denominator = 5 if count == 1 else 17
    outcomes = tuple(product((-1, 1), repeat=count))
    sign_effects = {signs: np.zeros_like(identity, dtype=complex) for signs in outcomes}
    granted = np.zeros_like(identity, dtype=complex)
    dephased = []
    weight_sum = 0
    for indices in product(range(3), repeat=count):
        mediator = frames[0][:, indices[0]]
        if count == 2:
            mediator = np.kron(mediator, frames[1][:, indices[1]])
        # Odd number of chosen axial rays needs the amplitude 2 - z. The
        # minus is in the analyzer bra on one distinguishable auxiliary tag.
        if indices.count(0) % 2:
            branches = ((2, axial, 1), (1, circular, -1))
        else:
            branches = ((1, circular, 1),)
        source = np.kron(identity, mediator[:, None]).reshape((3,) * (2 * count) + (dimension,))
        weight_sum += sum(weight for weight, _, _ in branches)
        for signs in outcomes:
            wave = source
            for j, sign in enumerate(signs):
                wave = (wave + sign * wave.swapaxes(j, count + j)) / 2
            flat = wave.reshape(dimension**2, dimension)
            sign_effects[signs] += sum(w for w, _, _ in branches) / denominator * (flat.conj().T @ flat)
            if all(sign == -1 for sign in signs):
                returned = np.einsum("m,dmj->dj", mediator.conj(), wave.reshape((dimension,) * 3))
                for w, mode, sign_at_return in branches:
                    amplitude = w / denominator * sign_at_return * np.vdot(mode, turn @ mode)
                    granted += amplitude * returned
                    dephased.append(amplitude * returned)
    assert weight_sum == denominator
    np.testing.assert_allclose(sum(sign_effects.values()), identity, atol=2e-14)
    np.testing.assert_allclose(granted.conj().T @ granted, identity / denominator**2, atol=2e-14)
    return granted, dephased


def check_ports(hand, count):
    axes, _ = law.port_vectors()
    label = np.eye(3)
    z = hand[-1]
    scale = 5 if count == 1 else 17
    # The extra complex ray checks that the port result also acts on coherent
    # input phases. The operator comparison checks every column and spectators.
    for axis in [*axes, [1, 1j, 0]]:
        spin = ray_frame(axis)
        frames = [spin] if count == 1 else [spin, label]
        k, _ = returned_comparison(frames, hand)
        ray = spin[:, 0] if count == 1 else np.kron(spin[:, 0], label[:, 0])
        expected = np.eye(len(ray)) + (z - 1) * np.outer(ray, ray.conj())
        np.testing.assert_allclose(scale * k, expected, atol=2e-13, rtol=0)
    if count == 2:
        # Three accepted phases on mutually orthogonal spin rays leave an
        # arbitrary spin unchanged while its logical label acquires phase z.
        product_on_grant = np.eye(9, dtype=complex)
        for axis in np.eye(3):
            k, _ = returned_comparison([ray_frame(axis), label], hand)
            product_on_grant = (scale * k) @ product_on_grant
        np.testing.assert_allclose(product_on_grant, np.kron(np.eye(3), np.diag([z, 1, 1])), atol=2e-13)


def quadrature_records(count, seed, cohort_seed, *, park=False, reverse=False):
    """Two-arm Ramsey read on the common granted output; report all original starts."""
    # The phase hand's actual axial/circular populations are 2/5 : 3/5
    # or 8/17 : 9/17 respectively. Commission that hand on the native seam.
    u = 3 if count == 1 else 9 / 4
    calibration, hand = instrument.commission(
        u, np.pi / 2, np.random.default_rng(seed), flip=reverse, park=park
    )
    frames = [np.eye(3)] * count
    k, alternatives = returned_comparison(frames, hand)
    x, y = np.eye(3)[:2]
    source = (x + y) / np.sqrt(2)
    read = (x + 1j * y) / np.sqrt(2)
    if count == 2:
        # Both logical triplets exist in separate label modes of one physical
        # sector. The first data stock occupies the selected material ray.
        source, read = np.kron(x, source), np.kron(x, read)
    probability = float(np.linalg.norm(k @ source) ** 2)
    yes = float(abs(np.vdot(read, k @ source)) ** 2 / probability)
    np.testing.assert_allclose(yes, (1 - hand[-1].imag) / 2, atol=1e-13)
    incoherent = [a @ source for a in alternatives]
    untagged = sum(abs(np.vdot(read, v)) ** 2 for v in incoherent)
    norm = sum(np.vdot(v, v).real for v in incoherent)
    np.testing.assert_allclose(untagged / norm, 0.5, atol=1e-14)

    # Separate fresh self banks use the existing common-key tracial commissioning.
    # Both self signs minus posts contrast zero for either live cross sign. Endpoint
    # sector pinching is then identity on these all-first-triplet preparations.
    starts = 2**24 if count == 1 else 2**28
    rng = np.random.default_rng(cohort_seed)
    ready = int(rng.binomial(starts, self_bank_ready_probability() ** count))
    grant = int(rng.binomial(ready, probability))
    clicks = int(rng.binomial(grant, float(np.clip(yes, 0, 1))))
    return {
        "station_seed": seed,
        "cohort_seed": cohort_seed,
        "hand_radians": calibration["circular_phase"],
        "self_and_cross_calibration_minus_counts": calibration["minus_AA_BB_AB"],
        "phase_hand_calibration_shots_per_bank": instrument.PILOTS,
        "posted_hand_contrast": calibration["observed_s"],
        "original_starts": starts,
        "self_banks_ready": ready,
        "ready_but_no_grant": ready - grant,
        "granted": grant,
        "granted_yes": clicks,
        "granted_no": grant - clicks,
        "conditional_yes_probability": round(yes, 12),
        "dephased_conditional_yes_probability": round(float(untagged / norm), 12),
    }, hand


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert law.PARAMETERS["port_charge"]["value"] == 0
    result = {}
    for count, menu in ((1, "single_triplet"), (2, "spin_and_logical_label")):
        records = {}
        arms = (("forward", {}), ("reverse", {"reverse": True}), ("parked", {"park": True}))
        for index, (arm, options) in enumerate(arms):
            records[arm] = []
            for seed in (282251, 282263):
                # Keep calibration paired across controls and use independent
                # original-start cohorts for the clicks of each comparison.
                row, hand = quadrature_records(count, seed, seed + 100 * count + 1000 * index, **options)
                if arm == "forward" and seed == 282251:
                    check_ports(hand, count)
                records[arm].append(row)
        result[menu] = records
    output = json.dumps(result, indent=2, allow_nan=False)
    if args.write:
        RESULT.write_text(output + "\n")
    elif json.loads(RESULT.read_text()) != result:
        raise ValueError("Calibrations or retained comparison records differ from the deposited result")
    print(output)


if __name__ == "__main__":
    main()

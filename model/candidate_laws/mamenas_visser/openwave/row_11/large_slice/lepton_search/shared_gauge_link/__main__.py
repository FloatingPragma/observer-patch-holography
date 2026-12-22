"""Read X's signed charge on a shared finite electric link at an archived seam."""

import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.executable_model.carrier import cell

from .....row_20.comparison_green.instrument import lean_labels
from ..direct_x_arrival import booking, work
from ..dressed_flux.__main__ import geometry
from ..electron_spin_charge import charge_readout


OUT = Path(__file__).with_name("receipt.json")
LEVELS = np.arange(-1, 2)
STOCK = np.repeat([0, 1], 3)
SHAPE = (6, 6, 3)
TOL = 2e-12


def ready(a, b):
    entry = np.zeros(SHAPE, dtype=complex)
    entry[:, :, 1] = np.outer(a, b)
    return entry


def tag(ray, marked):
    return np.pad(ray, (3, 0) if marked else (0, 3))


def dressed_exchange():
    """Construct a finite involution with no wrap at either electric boundary."""
    dimension = np.prod(SHAPE)
    index = np.arange(dimension).reshape(SHAPE)
    permutation = index.copy()
    for a, b, k in product(range(6), range(6), range(len(LEVELS))):
        target = k + STOCK[a] - STOCK[b]
        if 0 <= target < len(LEVELS):
            permutation[a, b, k] = index[b, a, target]
    perm = permutation.ravel()
    np.testing.assert_array_equal(perm[perm], np.arange(dimension))
    gauss_a = np.broadcast_to(STOCK[:, None, None] + LEVELS, SHAPE).ravel()
    gauss_b = np.broadcast_to(STOCK[None, :, None] - LEVELS, SHAPE).ravel()
    np.testing.assert_array_equal(gauss_a[perm], gauss_a)
    np.testing.assert_array_equal(gauss_b[perm], gauss_b)
    return perm


def exchange(wave, permutation):
    return wave.ravel()[permutation].reshape(SHAPE)


def local_turn(wave, turn):
    return np.einsum("ai,bj,ijk->abk", turn, turn, wave)


def abs_squared(wave):
    return np.abs(wave) ** 2


def report(wave, qin, x_test, p, q, boundary, link, electric):
    counts = abs_squared(wave)
    signed_seam = counts.sum(axis=(0, 1))
    charge = np.stack((STOCK[:, None] * np.ones((1, 6)),
                       STOCK[None, :] * np.ones((6, 1))), axis=-1).astype(int)
    crossing = (charge[:, :, 0] == 0) & (charge[:, :, 1] == 1) if qin == (1, 0) else (
        (charge[:, :, 0] == 1) & (charge[:, :, 1] == 0) if qin == (0, 1)
        else np.zeros((6, 6), dtype=bool)
    )
    loss_at_a = qin[0] - charge[:, :, 0]
    gain_at_b = charge[:, :, 1] - qin[1]
    support = counts.sum(axis=2) > TOL
    np.testing.assert_array_equal(loss_at_a[support], gain_at_b[support])
    mismatch = float(counts[(gain_at_b[:, :, None] != LEVELS)].sum())
    destination = 1 if qin == (1, 0) else 0
    if sum(qin) == 1:
        # The signed field detector is joined to an independent orbital
        # projection at the arrival address, without normalizing refusals.
        moved = int(qin[0] - qin[1])
        selected = wave[:, :, moved + 1] * crossing
        outgoing = x_test.conj() @ selected if destination == 0 else selected @ x_test.conj()
        tagged = float(abs_squared(outgoing).sum())
    else:
        tagged = 0.
    for a, b, k in zip(*np.nonzero(counts > TOL), strict=True):
        load = np.zeros(12)
        load[[p, q]] = [STOCK[a], STOCK[b]]
        load -= sum(qin)/12
        e_out = electric + LEVELS[k]*link
        gauss = boundary @ e_out - load
        interval_current = gain_at_b[a, b]*link
        continuity = boundary @ (interval_current - LEVELS[k]*link)
        np.testing.assert_allclose(gauss, -continuity, atol=TOL, rtol=0)
    return np.round(signed_seam, 12), round(mismatch, 12), round(tagged, 12), round(float(counts[crossing].sum()), 12)


def one_step_field(electric, initial_load, direction, link, boundary, curl):
    # The committed Ampere clock at duration one and scalar potential zero.
    # Its sign for the sourced current is opposite to positive arrival.
    current = -direction*link
    a0 = np.zeros_like(electric)
    a1 = -electric
    a2 = 2*a1 - a0 + current - curl.T @ (curl @ a1)
    final = a1 - a2
    np.testing.assert_allclose(final - electric, direction*link, atol=TOL, rtol=0)
    np.testing.assert_allclose(boundary @ final, initial_load - boundary @ current, atol=TOL, rtol=0)

    # Different readout of the staggered field energy than the link midpoint.
    energy0 = (electric @ electric + (curl @ a0) @ (curl @ a1))/2
    energy1 = (final @ final + (curl @ a1) @ (curl @ a2))/2
    field_gain = energy1 - energy0
    midpoint_gain = -(electric + final) @ current / 2
    np.testing.assert_allclose(field_gain, midpoint_gain, atol=TOL, rtol=0)
    np.testing.assert_allclose(field_gain, 19/60 if direction else 0, atol=TOL, rtol=0)
    return {"signed_link_increment": direction,
            "initial_electric_on_seam": round(float(electric @ link), 12),
            "final_electric_on_seam": round(float(final @ link), 12),
            "staggered_field_energy_gain": round(float(field_gain), 12)}


def coherence_echo(preparation, dressed):
    """Compare two parity reads with a persistent link, phase plate or copied bit."""
    result = {}
    for variant in ("persistent", "phase_reversed", "link_copied"):
        pairs = []
        for sign in (1, -1):
            first = (preparation + sign*exchange(preparation, dressed))/2
            if variant == "link_copied":
                # A separate record retains the first flux read. Sum all
                # projective sectors, with no conditioning on that record.
                branches = [first*np.eye(3)[k] for k in range(3)]
            else:
                phase = np.exp(1j*np.pi*LEVELS) if variant == "phase_reversed" else np.ones(3)
                branches = [first*phase]
            pairs.append([
                sum(float(abs_squared((branch + observed*exchange(branch, dressed))/2).sum())
                    for branch in branches)
                for observed in (1, -1)
            ])
        result[variant] = np.round(pairs, 12).tolist()
    assert result["persistent"] == [[.5, 0], [0, .5]]
    assert result["phase_reversed"] == [[0, .5], [.5, 0]]
    assert result["link_copied"] == [[.25, .25], [.25, .25]]
    return result


def finite_counts(probabilities, echo):
    """Two fixed simulated detector banks, with unconditioned joint events."""
    rates = np.array([
        probabilities["x_forward"]["dressed"]["tagged_x_and_signed_flux"],
        probabilities["x_reversed"]["dressed"]["tagged_x_and_signed_flux"],
        probabilities["y_forward"]["dressed"]["tagged_x_and_signed_flux"],
        probabilities["blank"]["dressed"]["tagged_x_and_signed_flux"],
        echo["persistent"][0][0] + echo["persistent"][1][1],
        echo["phase_reversed"][0][0] + echo["phase_reversed"][1][1],
        echo["link_copied"][0][0] + echo["link_copied"][1][1],
    ])
    labels = ["forward_x_with_positive_flux", "reverse_x_with_negative_flux",
              "y_in_x_detector", "blank_in_x_detector", "persistent_match",
              "phase_reversed_match", "link_copied_match"]
    shots = 65_536
    counts = np.asarray([np.random.default_rng(seed).binomial(shots, rates)
                         for seed in (896_628, 896_631)])
    radius = np.sqrt(np.log(2*counts.size/.01)/(2*shots))
    np.testing.assert_array_less(abs(counts/shots-rates), radius)
    return {"order": labels, "probabilities": rates.tolist(), "shots_each": shots,
            "two_banks": counts.tolist(), "simultaneous_99_probability_radius": round(float(radius), 12)}


def run():
    frame, clear, _, record = booking()
    x, y = frame[:, 0], frame[:, 1]
    q_cal = charge_readout(x)
    assert q_cal["source_minus_clear_reference_coulomb_units"] == 1
    p, q = record["source"], record["clear_receiver"]
    mapping = lean_labels(cell())
    boundary, curl, _ = geometry(mapping)
    link = np.eye(boundary.shape[1])[record["internal_seam"]]
    np.testing.assert_array_equal(boundary @ link, np.eye(12)[q] - np.eye(12)[p])
    coulomb = boundary.T @ np.linalg.inv(boundary @ boundary.T + np.ones((12, 12))/12)

    dressed = dressed_exchange()
    plain = np.arange(np.prod(SHAPE)).reshape(SHAPE).swapaxes(0, 1).ravel()
    marked_x, marked_y, host = tag(x, True), tag(y, True), tag(clear, False)
    arms = {
        "x_forward": (marked_x, host, (1, 0)),
        "x_reversed": (host, marked_x, (0, 1)),
        "y_forward": (marked_y, host, (1, 0)),
        "blank": (host, host, (0, 0)),
    }
    results, fields = {}, {}
    for name, (a, b, qin) in arms.items():
        preparation = ready(a, b)
        initial_load = qin[0]*np.eye(12)[p] + qin[1]*np.eye(12)[q] - sum(qin)/12
        electric = coulomb @ initial_load
        np.testing.assert_allclose(boundary @ electric, initial_load, atol=TOL, rtol=0)
        fields[name] = [one_step_field(electric, initial_load, direction, link, boundary, curl)
                        for direction in sorted({0, qin[0]-qin[1]})]
        for count in range(9):
            turn = work.lab.sim.rotation(p, q, count)
            np.testing.assert_allclose(turn[:3, 3:], 0, atol=TOL, rtol=0)
            np.testing.assert_allclose(turn[3:, :3], 0, atol=TOL, rtol=0)
            panel = {}
            for arm, perm in (("ordinary", None), ("dressed", dressed), ("undressed", plain)):
                branches = (
                    [(local_turn(preparation, turn), turn@marked_x)]
                    if perm is None else [
                        ((preparation + exchange(preparation, perm))/2, marked_x),
                        (local_turn((preparation - exchange(preparation, perm))/2, turn), turn@marked_x),
                    ]
                )
                for wave, _ in branches:
                    assert np.linalg.norm(wave)**2 <= 1+TOL
                reads = [report(wave, qin, filter_x, p, q, boundary, link, electric)
                         for wave, filter_x in branches]
                seam, mismatch, tagged, transfer = (np.sum(entries, axis=0) for entries in zip(*reads, strict=True))
                np.testing.assert_allclose(sum(seam), 1, atol=TOL, rtol=0)
                assert mismatch == (.5 if arm == "undressed" and sum(qin) == 1 else 0)
                assert transfer == (.5 if arm != "ordinary" and sum(qin) == 1 else 0)
                assert tagged == (.5 if arm == "dressed" and name.startswith("x") else 0)
                panel[arm] = {"flux_histogram_minus_zero_plus": seam.tolist(),
                              "Gauss_mismatch_probability": float(mismatch),
                              "tagged_x_and_signed_flux": float(tagged),
                              "charge_crossing_probability": float(transfer)}
            if name in results:
                assert results[name] == panel
            results[name] = panel
    echo = coherence_echo(ready(marked_x, host), dressed)
    return {"booking": record, "source_unit_calibration": q_cal, "lean_ports": [mapping[p], mapping[q]],
            "finite_basis_size": len(dressed), "ordinary_counts_checked": 9,
            "electric_levels_relative_to_prepared_coulomb_reference": LEVELS.tolist(),
            "response_at_all_posted_counts": results, "echo_outcomes": echo,
            "field_ledger_for_gauss_preserving_arms": fields,
            "simulated_banks": finite_counts(results, echo)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Shared gauge-link receipt differs from replay")
    print("Verified the original X contact, all nine ordinary postings, and the signed link and echo controls.")

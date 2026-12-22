"""Join the marked paired-field pickup to a one-rung phase and work comparison."""

import argparse
from fractions import Fraction
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

from ...mass_calibration_leptons.bridge_work import COLD_STORE, LEVELS, store_lift
from ..closed_return.__main__ import enroll
from ..coherent_optical_work.__main__ import ANALYZERS, BELL, read_archive
from ..cross_owner_field.__main__ import PICKUP, SOURCE, circuit_carrier
from ..gateway_pair_field.__main__ import exact_pickup, field_action, moments, paired_modes
from ..sourced_field_capture.__main__ import LAGS, LOAD_STEP, STEP, TOL, field_read, shared_optical_comparison


OUT = Path(__file__).with_name("receipt.json")
SHOTS = 2**36
SEEDS = (71293, 71333)
BYPASS = Fraction(1, 512)
SIGNED = np.array([1, -1, -1, 1])


def pulse(boundary, local, pairs, modes, active, orientation):
    curl, certificate = field_action(local, pairs, active)
    source, pickup = modes
    exact = exact_pickup(moments(certificate, source, pickup), LOAD_STEP)
    potentials, ledger = field_read(boundary, curl, source / sqrt(3), pickup / sqrt(3), orientation, LOAD_STEP)
    received = ledger["receiver_store_amplitudes_before_after"][1]
    np.testing.assert_allclose(
        [received, ledger["receiver_store_credit"]],
        [-orientation * float(exact["incident_midpoint"]), float(exact["store_credit"])],
        atol=TOL, rtol=0,
    )
    # Factor the positive final staggered field energy as a Euclidean norm.
    current = (potentials[-2] - potentials[-1]) / STEP
    midpoint = (potentials[-2] + potentials[-1]) / 2
    bound = Fraction(str(STEP))**2 * int(np.abs(certificate).sum(axis=1).max()) / 2
    assert bound < 4
    metric = np.eye(certificate.shape[0]) - STEP**2 * certificate / 8
    unseen = np.r_[np.linalg.cholesky(metric).T @ current, curl @ midpoint]
    np.testing.assert_allclose(
        [unseen @ unseen / 2, ledger["source_store_debit"]],
        [ledger["staggered_field_energy_at_end"], .5],
        atol=TOL, rtol=0,
    )
    # Each rail has its own receiver and residual field coordinates.
    one_excitation = np.kron(np.eye(2), np.r_[received, unseen][:, None])
    isometry = np.zeros((1 + one_excitation.shape[0], 3))
    isometry[0, 0] = 1
    isometry[1:, 1:] = one_excitation
    np.testing.assert_allclose(isometry.T @ isometry, np.eye(3), atol=TOL, rtol=0)
    receiver_channels = isometry[[1, 2 + len(unseen)]]
    np.testing.assert_array_equal(receiver_channels[:, 0], 0)
    pickup_only = receiver_channels[:, 1:]
    return pickup_only, potentials, {
        "courant_upper_bound": str(bound),
        "exact_signed_pickup_amplitude": str(-int(orientation) * exact["incident_midpoint"]),
        "exact_pickup_energy": str(exact["store_credit"]),
        "source_model_energy": ledger["source_store_debit"],
        "pickup_model_energy": ledger["receiver_store_credit"],
        "pickup_midpoint_work": ledger["field_work_at_receiver"],
        "residual_model_energy": ledger["staggered_field_energy_at_end"],
    }


def unchanged_posting(turn):
    lift = store_lift(turn)
    levels = np.arange(3) * LEVELS + COLD_STORE
    same = lift[np.ix_(levels, levels)]
    np.testing.assert_array_equal(same, np.diag(np.diag(turn)))
    d0, d1, _ = same.diagonal()
    gate = np.diag([d0 * d1 * d0**2, d1 * d0 * d0**2])
    np.testing.assert_allclose(gate, np.eye(2) * gate[0, 0], atol=TOL, rtol=0)
    return gate


def bell_laws(signal, posted, copy_rail=False):
    wave = np.kron(np.eye(2), posted @ signal) @ BELL
    density = np.outer(wave, wave.conj())
    if copy_rail:
        density = np.diag(density.diagonal())
    p_arrival = float(density.trace().real)
    p_unchanged = float(abs(posted[0, 0])**2)
    laws = []
    for analyzer in ANALYZERS:
        _, axis = np.linalg.eigh(analyzer)
        comparison = np.kron(axis, axis)
        coincidence = (comparison.conj().T @ density @ comparison).diagonal().real
        law = np.maximum(np.r_[coincidence, p_unchanged - p_arrival, 1 - p_unchanged], 0)
        np.testing.assert_allclose(law.sum(), 1, atol=TOL, rtol=0)
        laws.append(law / law.sum())
    return laws, p_arrival


def bank(laws, rng, confidence_log):
    counts = np.array([rng.multinomial(SHOTS, law) for law in laws])
    paid = counts[:, :4].sum(axis=1)
    if not np.all(paid):
        assert not np.any(paid)
        return {"coincidences_residual_field_and_changed_stores": counts.tolist()}
    signed = (counts[:, :4] @ SIGNED) / paid
    estimate = (1 + signed[0] - signed[1] + signed[2]) / 4
    radius = np.sqrt(2 * confidence_log / paid).sum() / 4
    return {"coincidences_residual_field_and_changed_stores": counts.tolist(),
            "conditional_bell_fidelity_99pct": [max(0., estimate - radius), min(1., estimate + radius)]}


def bypass_read(amplitude, unchanged, rng, confidence_log):
    # Balanced launch and comparison against a fixed, separately supplied reading.
    plus, minus = (unchanged * (amplitude + sign * float(BYPASS))**2 / 4 for sign in (1, -1))
    counts = rng.multinomial(SHOTS, [plus, minus, 1 - plus - minus])
    accepted = counts[:2].sum()
    contrast = (counts[0] - counts[1]) / accepted
    radius = sqrt(2 * confidence_log / accepted)
    interval = [max(-1., contrast - radius), min(1., contrast + radius)]
    if amplitude:
        assert min(value * np.sign(amplitude) for value in interval) > .95
    else:
        assert interval[0] < 0 < interval[1]
    return {"plus_minus_and_refusal": counts.tolist(), "conditional_signed_contrast_99pct": interval}


def run():
    turns, archive = read_archive()
    topology, original, cycle, directions, _, _ = enroll()
    boundary, local, _, modes, carrier = circuit_carrier(topology, cycle, directions)
    pairs, _ = paired_modes(topology, cycle, carrier["cycle"], local)
    direct, = (i for i, row in enumerate(carrier["cycle"])
               if set(map(tuple, row["gateway"])) == {SOURCE, PICKUP})
    arms = {
        name: pulse(boundary, local, pairs, modes, active, orientation)
        for name, active, orientation in (
            ("paired", {direct}, 1.), ("reversed", {direct}, -1.), ("split", set(), 1.),
        )
    }
    np.testing.assert_array_equal(arms["paired"][0], -arms["reversed"][0])
    np.testing.assert_array_equal(arms["split"][0], 0)

    # Use each endpoint's local field tap as a scalar-phase-only overlay.
    owner_ids = {owner["row"]: i for i, owner in enumerate(topology["enrolled_owners"])}
    site_ids = {row["owner"]: i for i, row in enumerate(carrier["cycle"])}
    width = len(law.LABELLING)
    taps = []
    for face in carrier["local_faces"]:
        row, port = face["owner"], face["gateway_port"]
        tap = tuple(sorted((port, min(set(face["face_ports"]) - {port}))))
        index = site_ids[row] * width + law.LABELLING.index(tap)
        taps.append((owner_ids[row], list(tap), [np.cumsum(arm[1][1:LAGS + 1, index]) for arm in arms.values()]))
    optical = shared_optical_comparison(topology, original, taps)

    tests = len(turns) * len(SEEDS) * (3 * 3 + len(arms))
    confidence_log = log(2 * tests / .01)
    panels = []
    for count, turn in enumerate(turns):
        posted = unchanged_posting(turn)
        unchanged = float(abs(posted[0, 0])**2)
        paired, p_arrival = bell_laws(arms["paired"][0], posted)
        copied, p_copied = bell_laws(arms["paired"][0], posted, copy_rail=True)
        split, p_split = bell_laws(arms["split"][0], posted)
        assert p_arrival > 0 and p_copied == p_arrival and p_split == 0
        exact_credit = Fraction(arms["paired"][2]["exact_pickup_energy"])
        np.testing.assert_allclose(p_arrival / unchanged, 2 * float(exact_credit), atol=TOL, rtol=0)
        exact = [float(sum(law[:4] @ SIGNED * sign for law, sign in zip(laws, (1, -1, 1), strict=True))
                       / p_arrival / 4 + .25) for laws in (paired, copied)]
        np.testing.assert_allclose(exact, [1., .5], atol=TOL, rtol=0)
        banks = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, count])
            reads = {name: bank(laws, rng, confidence_log)
                     for name, laws in (("paired", paired), ("copied_rail", copied), ("split", split))}
            assert reads["paired"]["conditional_bell_fidelity_99pct"][0] > .99
            assert reads["copied_rail"]["conditional_bell_fidelity_99pct"][1] < .51
            reference = {name: bypass_read(float(arm[0][0, 0]), unchanged, rng, confidence_log)
                         for name, arm in arms.items()}
            banks.append({"seed": seed, "phase_and_work": reads, "independent_signed_reference": reference})
        panels.append({"posted_negative_count": count, "exact_paid_arrival_probability": p_arrival,
                       "exact_paired_and_copied_fidelities": exact, "banks": banks})
    held_rate = sum(row["exact_paid_arrival_probability"] * frequency
                    for row, frequency in zip(panels, archive["held_original_count_frequencies"], strict=True))
    return {"archive": archive, "phase_only_overlay": optical, "field_step_model_time": STEP,
            "pickup_appointment": LOAD_STEP, "field_ledgers": {name: arm[2] for name, arm in arms.items()},
            "bank_shots_per_setting": SHOTS, "independent_bypass_amplitude": str(BYPASS),
            "held_count_weighted_paid_arrival_probability": held_rate / optical["held_appointments"],
            "exact_vacuum_pickup_probability": 0,
            "comparisons": panels}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(), allow_nan=False), parse_float=lambda x: round(float(x), 12))
    if args.write:
        OUT.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Paired-field coherent arrivals differ from the saved observer receipt")
    interval = min(bank["phase_and_work"]["paired"]["conditional_bell_fidelity_99pct"][0]
                   for row in result["comparisons"] for bank in row["banks"])
    print("Paid arrivals per held start", result["held_count_weighted_paid_arrival_probability"],
          "minimum 99% paired Bell fidelity", interval)


if __name__ == "__main__":
    main()

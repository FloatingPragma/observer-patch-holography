"""Signed shared-bank and signed remote-meter controls at the enrolled marked seam."""

import json
from math import comb, log, sqrt

import numpy as np

from ...lepton_search import shared_spectators as lab
from ...lepton_search.spectator_work_meter import enrolled
from ..particle_family_readout import marked_chart, recorded_owners


def test():
    _, _, stocks, digest = enrolled()
    src, peer = (stocks[i, port] for i, port in enumerate(lab.PORTS))
    _, bookings, chart = marked_chart(recorded_owners()[0])
    tx, ty, tz = [1j * lab.law.hat(axis) for axis in chart]
    _, basis = np.linalg.eigh(tz)
    circular = (basis[:, -1], basis[:, 0])
    # A signed click is +1 or -1 on the two circular rays and 0 on the third.
    projectors = [np.outer(v, v.conj()) for v in basis.T]
    np.testing.assert_allclose(sum(projectors), np.eye(3), atol=1e-14)
    swap = np.eye(9).reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9)
    retained = [(np.eye(9) + sign * swap) / 2 for sign in (-1, 1)]
    ladders = [(tx + sign * 1j * ty) / np.sqrt(2) for sign in (1, -1)]
    charge = lab.law.SECTORS[1]
    original = json.loads(lab.RECEIPT.read_bytes())["capture"]
    captured = np.frombuffer(bytes.fromhex(original["sign1"]), "u1").reshape(2, 33)
    assert captured[0, 31] == captured[1, 31]
    commutator_norms = []
    for op in ladders:
        full = np.zeros((6, 6), complex)
        full[3:, 3:] = op
        np.testing.assert_array_equal(charge @ full - full @ charge, 0)
        commutator_norms.append(float(np.linalg.norm(charge @ full - full @ charge)))
    arms = {}
    for label, op in zip(("raising", "lowering", "native"), [*ladders, np.eye(3)]):
        refusal = np.eye(3) - op.conj().T @ op
        np.testing.assert_allclose(refusal @ refusal, refusal, atol=1e-13)
        rows = {}
        for reference_name, reference in zip(
            ("original", "positive", "negative"), (peer, *circular)
        ):
            bank = np.zeros(9)
            remote_native = np.zeros(3)
            remote_joint = np.zeros(3)
            for branch in (op, refusal):
                source = branch @ src
                weight = np.linalg.norm(source) ** 2
                if weight < 1e-27:
                    continue
                source /= np.sqrt(weight)
                p = np.clip((1 - abs(np.vdot(reference, source)) ** 2) / 2, 0, 1)
                for n in range(9):
                    mass = weight * comb(8, n) * p**n * (1 - p) ** (8 - n)
                    bank[n] += mass
                    turn = lab.sim.rotation(*lab.PORTS, n)[3:, 3:]
                    rotated = turn @ reference
                    analyzers = [turn @ proj @ turn.conj().T for proj in projectors]
                    remote_native += mass * np.array(
                        [np.vdot(rotated, a @ rotated).real for a in analyzers]
                    )
                # Alternative single joint SWAP comparison. Sum both recorded branches.
                for outcome in retained:
                    after = outcome @ np.kron(source, reference)
                    remote_joint += weight * np.array(
                        [
                            np.vdot(after, np.kron(np.eye(3), proj) @ after).real
                            for proj in projectors
                        ]
                    )
            for distribution in (bank, remote_native, remote_joint):
                np.testing.assert_allclose(distribution.sum(), 1, atol=1e-13)
            rows[reference_name] = {
                "eight_shot_count_probabilities": bank.tolist(),
                "mean_minus_fraction": float(bank @ np.arange(9) / 8),
                "ordinary_signed_remote_mean": float(remote_native @ [-1, 0, 1]),
                "retained_signed_remote_mean": float(remote_joint @ [-1, 0, 1]),
                "retained_remote_click_probabilities_negative_zero_positive": remote_joint.tolist(),
            }
        arms[label] = rows

    def difference(reference, key):
        return arms["raising"][reference][key] - arms["lowering"][reference][key]

    contrasts = {ref: difference(ref, "mean_minus_fraction") for ref in arms["native"]}
    np.testing.assert_allclose(contrasts["original"], 0, atol=1e-13)
    np.testing.assert_allclose(
        contrasts["positive"], -contrasts["negative"], atol=1e-13
    )
    np.testing.assert_allclose(
        difference("original", "ordinary_signed_remote_mean"), 0, atol=1e-13
    )
    np.testing.assert_allclose(
        arms["native"]["original"]["retained_signed_remote_mean"], 0, atol=1e-13
    )
    signed = [
        arms[k]["original"]["retained_signed_remote_mean"]
        for k in ("raising", "lowering")
    ]
    np.testing.assert_allclose(np.mean(signed), 0, atol=1e-13)
    assert abs(contrasts["positive"]) > 1e-6 and signed[0] > 1e-6
    # Independent meter registrations under the declared alternative apparatus.
    starts = 65536
    seeds = np.random.SeedSequence(0x770210).spawn(3)
    registrations = {}
    half = sqrt(2 * log(2 * len(seeds) / 0.01) / starts)
    for label, seed in zip(arms, seeds, strict=True):
        row = arms[label]["original"]
        prob = np.maximum(
            row["retained_remote_click_probabilities_negative_zero_positive"], 0
        )
        clicks = np.random.default_rng(seed).multinomial(starts, prob / np.sum(prob))
        reading = float(clicks @ [-1, 0, 1] / starts)
        assert abs(reading - row["retained_signed_remote_mean"]) < half
        registrations[label] = {
            "signed_click_counts_minus_zero_plus": clicks.tolist(),
            "mean": reading,
        }
    return {
        "capture_sha256": digest,
        "orientation": bookings,
        "original_gateway_minus_counts_sweep_one": int(captured[0, 31]).bit_count(),
        "shared_minus_fraction_raising_less_lowering": contrasts,
        "retained_signed_remote_means_real_peer_raising_lowering": signed,
        "retained_mean_randomized_ladder_or_native_real_source": float(np.mean(signed)),
        "protected_charge_commutator_norm": max(commutator_norms),
        "controlled_receiver_registrations": registrations,
        "controlled_receiver_starts_per_arm": starts,
        "controlled_receiver_simultaneous_99_half_width": half,
        "arms": arms,
    }

"""Check weak and scalar premises and the clock scale on level-202 receipts."""

import argparse
from decimal import Decimal, localcontext
import gzip
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.cosmology import C, PLANCK_LENGTH, postdictions
from model.experiments.mamenas_visser_family_measurements.family_discriminators.scalar_boson import (
    __main__ as scalar_meter,
)
from model.experiments.mamenas_visser_formation.dynamic_slice import rotation

from ....observer_metrology.weak.z_resonance import instrument as neutral_meter
from ....row_22.archive_colour_families import measure as archive_reader

HERE = Path(__file__).resolve().parent


def weak():
    path = HERE / "results.json"
    payload = path.read_bytes()
    rows = json.loads(payload)["experiments"]
    readouts = []
    for panel, row in enumerate(rows):
        rotations = [rotation(*pair, setting)[:3, :3]
                     for pair, setting in zip(row["legs"], row["clipped_settings"], strict=True)]
        np.testing.assert_allclose(np.imag(rotations), 0, atol=2e-12, rtol=0)
        first, *_, last = np.real(rotations)
        for lab in row["laboratories"]:
            for labels in ("01", "10"):
                for bank in lab["charge_exchange_counts"][labels].values():
                    # Each final total is read jointly, separately for both signs.
                    assert not any(bank[i] for i in (0, 3, 4, 7))
        p, q = row["legs"][-1]
        host = law.port_vectors()[0][p] + 0.318 * law.port_vectors()[0][q]
        host /= np.linalg.norm(host)
        plus, minus = neutral_meter.circular(host)
        np.testing.assert_allclose(plus, minus.conj() * np.vdot(minus.conj(), plus),
                                   atol=2e-12, rtol=0)
        for delay in neutral_meter.STOPS:
            word = np.linalg.matrix_power(first, int(delay))
            left, right = (abs(host @ word @ state)**2 for state in (plus, minus))
            np.testing.assert_allclose(left, right, atol=2e-12, rtol=0)
        banks = {}
        # Same receiver with a real host, then both orientations of a
        # handed reference. All starts and terminal branches are counted.
        for setting in ("live", "circular_plus", "circular_minus"):
            raw = neutral_meter.live_records(first, last, host, setting,
                                             np.random.default_rng([20261130610, panel]))
            banks[setting] = {key: value.tolist() for key, value in raw.items()}
        # The two circular references interchange the bright and dark
        # booking probabilities at delay zero.
        assert banks["circular_plus"]["joint"][0][0][0] == neutral_meter.SHOTS
        assert banks["circular_minus"]["joint"][1][0][0] == neutral_meter.SHOTS
        readouts.append({"source_core_row": row["source_core_row"], "sweeps": row["sweeps"],
                         "neutral_receiver": banks})
    stops = len(neutral_meter.STOPS)
    simulated_arms = len(rows) * stops * 2
    difference_error = 2 * sqrt(log(2 * simulated_arms / .01) / (2 * neutral_meter.SHOTS))
    worst = max(abs(a[3] - b[3]) / neutral_meter.SHOTS for row in readouts for a, b in
                zip(*row["neutral_receiver"]["live"]["joint"], strict=True))
    assert worst < difference_error
    return {"archive_assay_sha256": sha256(payload).hexdigest(),
            "starts_per_neutral_source_and_stop": neutral_meter.SHOTS,
            "delays": neutral_meter.STOPS.tolist(),
            "two_port_total_change_counts_opposite_input": 0,
            "two_port_number_comparisons": len(rows) * 2 * 2 * 2,
            "largest_real_host_dark_rate_difference": worst,
            "dark_rate_difference_99_error": difference_error,
            "neutral_reads": readouts}


def scalar():
    payload = archive_reader.RECEIPT.read_bytes()
    packet = json.loads(gzip.decompress(payload))
    run = json.loads(archive_reader.RUN.read_bytes())
    archive_reader.verify_excerpt(packet["excerpts"], run["archive"], packet["source"])
    pair_tags = (scalar_meter.OMEGA.reshape(3, 3), scalar_meter.XI.reshape(3, 3))
    np.testing.assert_allclose(np.vdot(*pair_tags), 0, atol=2e-12, rtol=0)
    mixed = np.eye(3) / 3
    swap = np.eye(9).reshape(3, 3, 3, 3).transpose(1, 0, 2, 3).reshape(9, 9)
    minus_effect = (np.eye(9) - swap) / 2
    shuffled = float(np.trace(minus_effect @ np.kron(mixed, mixed)))
    assert abs(shuffled - 1/3) < 1e-15
    readers = [np.random.default_rng(seed) for seed in (20261130627, 20261130649)]
    shots = 2**20
    bank_count = len(readers) * 3 * len(archive_reader.STOPS) * len(packet["excerpts"])
    error = sqrt(log(2 * bank_count / .01) / (2 * shots))
    readouts = []
    for owner in packet["excerpts"]:
        word = owner["sector_word"]
        p, q = next((p, q) for p, q in law.LABELLING if not (word & (1 << p | 1 << q)))
        for sweep, (frames, _) in archive_reader.replay_owner(owner).items():
            a, b = frames[[p, q]]
            arrived = [a @ state @ b.T for state in pair_tags]
            for tag in arrived:
                # Each sharp-sector marginal stays I/3 for either source.
                # Any independently prepared comparison stock therefore
                # reads exactly the same SWAP probability.
                np.testing.assert_allclose(tag @ tag.conj().T, mixed, atol=5e-12, rtol=0)
                np.testing.assert_allclose(tag.conj().T @ tag, mixed, atol=5e-12, rtol=0)
            arrive_trace = abs(np.vdot(pair_tags[0], arrived[0]))**2
            np.testing.assert_allclose(arrive_trace, (np.trace(a @ b.T) / 3)**2,
                                       atol=5e-12, rtol=0)
            np.testing.assert_allclose(np.vdot(arrived[0], arrived[1]), 0, atol=5e-12, rtol=0)
            # A fixed terminal SWAP compares the members of the same prepared pair.
            # Scrambling partners across independent copies preserves both marginals.
            minus = [float(np.vdot(tag.ravel(), minus_effect @ tag.ravel()).real)
                     for tag in arrived]
            np.testing.assert_allclose(minus, [np.linalg.norm(tag - tag.T)**2 / 4 for tag in arrived],
                                       atol=5e-12, rtol=0)
            minus_counts = [reader.binomial(shots, [*minus, shuffled]).tolist() for reader in readers]
            readouts.append({"core_row": owner["reported_row"], "sweep": sweep, "ports": [p, q],
                             "fixed_trace_probability": float(round(arrive_trace, 12)),
                             "fixed_joint_swap_minus_probabilities_trace_foil_shuffled": [*minus, shuffled],
                             "fixed_joint_swap_minus_counts_by_reader": minus_counts})
    differences = np.array([
        [(trace - foil) / shots for trace, foil, _ in row["fixed_joint_swap_minus_counts_by_reader"]]
        for row in readouts
    ])
    resolved = (np.min(differences, axis=1) > 2 * error) | (np.max(differences, axis=1) < -2 * error)
    return {"archive_excerpt_sha256": packet["source"]["excerpt_payload_sha256"],
            "original_station_click_bits_verified": len(packet["excerpts"]) * 1000 * 24,
            "fixed_trace_probability_range": [
                limit(row["fixed_trace_probability"] for row in readouts) for limit in (min, max)
            ],
            "local_same_sector_negative_swap_probability_either_tag": "1/3",
            "local_same_sector_negative_swap_probability_matched_pure_control": "0",
            "joint_transported_tag_overlap": 0,
            "fixed_joint_swap_shots_per_tag_and_reader": shots,
            "fixed_joint_swap_number_of_banks": bank_count,
            "fixed_joint_swap_simultaneous_99_error_per_probability": error,
            "fixed_joint_swap_stops_with_both_readers_resolving_same_sign": int(resolved.sum()),
            "scalar_reads": readouts}


def capacity():
    """Replay the existing horizon branch against the archived clock unit."""
    screen = postdictions(matter_fraction=None)
    run = json.loads(archive_reader.RUN.read_bytes(), parse_float=Decimal)
    archive = run["archive"]["independent_client_verification"]
    last = archive["center_checkpoints"][-1]
    vacuum = screen["conditional_vacuum"]
    with localcontext() as context:
        context.prec = 32
        trial_seconds = last["reference_visits"] * PLANCK_LENGTH / C
        trial_log_expansion = trial_seconds * vacuum["H_Lambda_per_second"]
    return {"screen_level": screen["level"], "screen_cells": screen["carrier"]["cells"],
            "conditional_vacuum": vacuum, "last_booked_sweep": last["sweep"],
            "decoded_reference_visits": last["reference_visits"],
            "trial_assumption": "one adopted Planck time per decoded reference visit",
            "trial_elapsed_seconds": trial_seconds,
            "trial_vacuum_log_expansion": trial_log_expansion}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    checks = {"weak": weak, "scalar": scalar, "capacity": capacity}
    parser.add_argument("comparison", choices=checks)
    args = parser.parse_args()
    print(json.dumps(checks[args.comparison](), indent=2, allow_nan=False, default=str))

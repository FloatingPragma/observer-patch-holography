"""Rebook the X gateway with a complete finite panel for additive charge."""

import argparse
from itertools import combinations
import json
from math import comb
from pathlib import Path

import numpy as np

from ..electron_spin_charge import charge_readout
from ..spectator_work_meter import enrolled, lab


OUT = Path(__file__).with_name("receipt.json")
TOL = 2e-12
TRIALS = 2**19


def projector(ray):
    return np.outer(ray, ray.conj())


def orthogonal_settings(chart):
    settings = [(f"{i}>{j}", chart[:, i], chart[:, j])
                for i in range(3) for j in range(3) if i != j]
    for i, j in combinations(range(3), 2):
        k = 3 - i - j
        partner = chart[:, k]
        for label, phase in (("re+", 1), ("re-", -1), ("im+", 1j), ("im-", -1j)):
            ray = (chart[:, i] + phase * chart[:, j]) / np.sqrt(2)
            settings.extend([(f"{i}{j}{label}>{k}", ray, partner),
                             (f"{k}>{i}{j}{label}", partner, ray)])
    return settings


def drift_design(settings, turns, weights):
    basis = [np.diag([1., -1., 0.]) / np.sqrt(2),
             np.diag([1., 1., -2.]) / np.sqrt(6)]
    for i, j in combinations(range(3), 2):
        swap = np.outer(np.eye(3)[i], np.eye(3)[j])
        basis.extend([(swap + swap.T) / np.sqrt(2), 1j * (swap - swap.T) / np.sqrt(2)])
    basis = np.array(basis)
    # Return paired observer drifts and the local effect of a fair booking.
    drift = turns[:, None].conj().transpose(0, 1, 3, 2) @ basis @ turns[:, None] - basis
    mean = np.einsum("n,noij->oij", weights, drift)
    design = []
    for _, a, b in settings:
        pair = np.array([a, b])
        design.append(np.einsum("ri,oij,rj->ro", pair.conj(), mean, pair).real.ravel())
    singular_values = np.linalg.svd(design, compute_uv=False)
    assert singular_values[-1] > 1e-6
    return singular_values


def observed_rates(settings, x, turns, fair):
    exact = []
    charge = projector(x)
    for _, a, b in settings:
        rays = np.array([a, b])
        np.testing.assert_allclose(np.vdot(a, b), 0, atol=TOL, rtol=0)
        before = abs(rays @ x.conj())**2
        after = abs(np.einsum("nij,rj->nri", turns, rays) @ x.conj())**2
        exact.append([before, fair @ after])
    exact = np.array(exact)
    np.testing.assert_allclose(charge @ charge, charge, atol=TOL, rtol=0)
    totals = np.diff(exact, axis=1)[:, 0].sum(axis=1)
    seed = [6396870, 6396871]
    samples = np.stack([np.random.default_rng(s).binomial(TRIALS, exact.clip(0, 1))
                        for s in seed])
    means = samples / TRIALS
    score = np.diff(means, axis=2)[:, :, 0].sum(axis=2)
    # Bound every count bank simultaneously; each summed drift uses four reads.
    halfwidth = np.sqrt(np.log(2 * samples.size / .01) / (2 * TRIALS))
    np.testing.assert_array_less(abs(means - exact), halfwidth)
    resolved = (np.min(abs(score), axis=0) > 4*halfwidth) & (score[0]*score[1] > 0)
    real_inputs = np.array(["im" not in label for label, _, _ in settings])
    index = int(np.argmax(abs(totals)))
    return {
        "labels": [s[0] for s in settings],
        "order": ["trial_before_or_after_local_turn", "donor_or_peer"],
        "probabilities": np.round(exact, 11).tolist(),
        "independent_seeds": seed, "trials_per_read": TRIALS,
        "local_counts_by_station": samples.tolist(),
        "simultaneous_99_total_drift_halfwidth": round(float(4*halfwidth), 11),
        "both_stations_exclude_zero_on": int(resolved.sum()),
        "real_settings": int(real_inputs.sum()),
        "both_stations_exclude_zero_on_real_settings": int((resolved & real_inputs).sum()),
        "largest_exact_net_drift": round(float(totals[index]), 11),
        "largest_net_drift_setting": settings[index][0],
    }


def retained_control(x, y, turns):
    laws = {}
    for label, a, b in (("forward", x, y), ("reverse", y, x), ("blank", y, y)):
        incoming = np.outer(a, b)
        pair = [(incoming + sign*incoming.T)/2 for sign in (1, -1)]
        # A common turn and inverse-transported terminal meter are applied
        # to both ends, independently of the measured parity.
        for turn in turns:
            axis = turn @ x
            axes = [np.eye(3) - projector(axis), projector(axis)]
            result = np.zeros((2, 2, 2))
            for idx, branch in enumerate(pair):
                wave = turn @ branch @ turn.T
                for i, A in enumerate(axes):
                    for j, B in enumerate(axes):
                        result[idx, i, j] = np.linalg.norm(A @ wave @ B.T)**2
            expected = np.zeros_like(result)
            if label == "blank":
                expected[0, 0, 0] = 1
            else:
                expected[:, 0, 1] = expected[:, 1, 0] = .25
            np.testing.assert_allclose(result, expected, rtol=0, atol=TOL)
        laws[label] = np.round(result, 11).tolist()
    return laws


def run():
    owners, words, stocks, digest = enrolled()
    _, _, frames = lab.first_internal(owners)
    port_a, port_b = lab.PORTS
    assert list((words >> [port_a, port_b]) & 1) == [1, 1]
    archive = json.loads(lab.RECEIPT.read_text())
    first_banks = np.frombuffer(bytes.fromhex(archive["capture"]["sign1"]), "u1").reshape(2, 33)
    assert first_banks[0, 31] == first_banks[1, 31]
    count = int(first_banks[0, 31]).bit_count()
    assert count == 2
    x, y, _ = frames[0, port_a].T
    np.testing.assert_allclose(x, stocks[0, port_a], atol=TOL, rtol=0)
    full = np.array([lab.sim.rotation(*lab.PORTS, n) for n in range(9)])
    np.testing.assert_allclose(full[:, :3, 3:], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(full[:, 3:, :3], 0, atol=TOL, rtol=0)
    turns = full[:, 3:, 3:]
    np.testing.assert_allclose(turns.conj().transpose(0, 2, 1) @ turns,
                               np.broadcast_to(np.eye(3), turns.shape), atol=TOL, rtol=0)
    fair = np.array([comb(8, n) for n in range(9)]) / 256
    settings = orthogonal_settings(frames[0, port_a])
    singular = drift_design(settings, turns, fair)
    return {
        "archive_uri": archive["uri"], "archive_etag": archive["etag"],
        "capture_sha256": digest, "rows_and_ports": list(map(list, zip(lab.ROWS, lab.PORTS))),
        "first_actual_gateway_mask": int(first_banks[0, 31]),
        "original_enrollment_sign_sweeps": [1, 2],
        "original_enrollment_terminal_bits": 96,
        "independent_native_sector_charge": charge_readout(x),
        "fair_count_law_numerators_over_256": np.round(256*fair).astype(int).tolist(),
        "paired_additive_drift_design_singular_values": np.round(singular, 11).tolist(),
        "paired_additive_drift_design_rank": int(len(singular)),
        "example_one_axis_counting_control": observed_rates(settings, x, turns, fair),
        "retained_same_sector_orbital_exchange": retained_control(x, y, turns),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    elif result != json.loads(OUT.read_text()):
        raise SystemExit("Fresh-charge conservation receipt differs from replay")
    print("Verified the archived X gateway, all 30 paired tomography settings and the signed orbital exchange control.")

"""Read the originally marked stock's clock tag on the same retained transfer."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..neutral_current import archive, reciprocal, recorded_owners, sim
from ..neutral_partner_return import axes
from ..partner_clock_tags.__main__ import REPORT as CLOCKS, offered_partner
from ..partner_repeat_decoder.__main__ import REPORT as REPEATS, WORDS, likelihood, unlike_probability
from ..retained_host_rejection.__main__ import enroll


REPORT = Path(__file__).with_name("receipt.json")
SHOTS = 2**22
PHASE_SHOTS = 2**24
SEEDS = (981479, 981481)
TOL = 2e-12
MARGIN = log(2 * 512/.01)


def tag_bank(gate):
    frames, phases = [], []
    for sector in (gate[:3, :3], gate[3:, 3:]):
        circular, angles, pole = axes(sector)
        frames.append(np.column_stack((pole, circular)))
        phases.append(np.r_[0, angles])
    for i, neutral_line in enumerate(frames[0].T):
        for j, marked_line in enumerate(frames[1].T):
            neutral = np.r_[neutral_line, np.zeros(3)]
            marked = np.r_[np.zeros(3), marked_line]
            arrangements = np.stack((np.outer(neutral, marked), np.outer(marked, neutral)))
            difference = phases[0][i] - phases[1][j]
            for incoming in arrangements:
                for s, t in WORDS:
                    shared = gate @ (incoming + s*incoming.T)/2
                    returned = (shared + t*shared.T)/2
                    amplitudes = np.einsum("dij,ij->d", arrangements.conj(), returned)
                    np.testing.assert_allclose(returned, np.einsum("d,dij->ij", amplitudes, arrangements),
                                               atol=TOL, rtol=0)
                    weight = (1 + s*t*np.cos(difference))/8
                    np.testing.assert_allclose(abs(amplitudes)**2, [weight]*2, atol=TOL, rtol=0)
    return phases


def routed_counts(rounds, populations, phases, rng):
    reference = rng.multinomial(SHOTS, populations)
    gaps = np.array([phase[1] for phase in phases])
    readings = np.stack((np.cos(gaps), np.sin(gaps)), axis=1)
    calibration = rng.binomial(PHASE_SHOTS, (1 + readings)/2)
    vector = 2*calibration/PHASE_SHOTS - 1
    measured = np.arctan2(vector[:, 1], vector[:, 0])
    phase_radius = float(np.arcsin(2*sqrt(MARGIN/PHASE_SHOTS)))
    np.testing.assert_allclose(measured, gaps, atol=phase_radius, rtol=0)
    estimated = np.stack((np.zeros(2), measured, -measured), axis=1)
    result = []
    for index, angle in enumerate(phases[0]):
        model = likelihood(rounds, unlike_probability(angle, phases[1]))
        calibrated = likelihood(rounds, unlike_probability(estimated[0, index], estimated[1]))
        decoder = (calibrated * reference[:, None]).argmax(axis=0)
        probabilities = populations[:, None] * model
        exact = float(sum(row[decoder == j].sum() for j, row in enumerate(probabilities)))
        weights = np.rint(np.tile(probabilities/2, (2, 1, 1))*10**13).astype(np.int64).ravel()
        weights[weights.argmax()] += 10**13 - weights.sum()
        draws = rng.multinomial(SHOTS, weights/10**13).reshape(2, 3, rounds+1)
        compared = np.stack([draws[:, :, decoder == j].sum(axis=-1) for j in range(3)], axis=-1)
        transferred = int(compared[1].sum())
        agreement = float(np.trace(compared[1])/transferred)
        radius = sqrt(MARGIN/(2*transferred)) + TOL
        assert abs(agreement-exact) <= radius
        assert abs(transferred/SHOTS - .5) <= sqrt(MARGIN/(2*SHOTS)) + TOL
        if index == 0:
            np.testing.assert_allclose(model[1], model[2], atol=TOL, rtol=0)
            assert exact <= populations[0] + populations[1] + TOL
        else:
            assert agreement - radius > .995
        result.append({"clear_probe_line": index, "clock_tag_and_prediction_by_charge_order": compared.tolist(),
                       "exchanged_accuracy_interval": np.round([max(0, agreement-radius),
                                                                min(1, agreement+radius)], 12).tolist(),
                       "exact_agreement": round(exact, 12),
                       "all_sign_count_records_sha256": sha256(draws.astype("<i8").tobytes()).hexdigest()})
    return {"independent_clock_line_standard": reference.tolist(), "reference_ramsey_clicks": calibration.tolist(),
            "reference_phase_rad": np.round(measured, 12).tolist(), "phase_radius": round(phase_radius, 12),
            "comparisons": result}


def run():
    previous = json.loads(CLOCKS.read_bytes())
    rounds = json.loads(REPEATS.read_bytes())["rounds"]
    assert rounds == 512
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    cases = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, destination, _ = reciprocal(center, slot, peers)
        _, source = enroll(center, slot, peers)
        offers = offered_partner(peer, destination, set(source["receiver_local_pass_numbers"]))
        partner, gap, weight = zip(*offers, strict=True)
        for address in sorted(set(partner)):
            mask = np.asarray(partner) == address
            marked = np.asarray(weight)[mask].mean(axis=0)
            np.testing.assert_allclose(marked[1], marked[2], atol=TOL, rtol=0)
            gate = sim.rotation(*sorted((address, destination)), sim.SHOTS)
            phases = tag_bank(gate)
            np.testing.assert_allclose(np.asarray(gap)[mask], phases[1][1], atol=TOL, rtol=0)
            earlier, = (item for item in previous["transfers"] if item["peer_row"] == peer["reported_row"]
                        and item["marked_and_receiving_ports"] == [address, destination])
            assert earlier["appointments"] == mask.sum()
            record = [routed_counts(rounds, marked, phases, rng) for rng in labs]
            cases.append({"peer_row": peer["reported_row"], "marked_and_receiving_ports": [address, destination],
                          "held_appointments": int(mask.sum()), "original_marked_clock_weights": np.round(marked, 12).tolist(),
                          "labs": record})
    assert sum(case["held_appointments"] for case in cases) == 1498
    return {"clock_receipt_sha256": sha256(CLOCKS.read_bytes()).hexdigest(),
            "repeat_receipt_sha256": sha256(REPEATS.read_bytes()).hexdigest(),
            "starts_per_bank": SHOTS, "phase_starts_per_bank": PHASE_SHOTS,
            "rounds": rounds, "seeds": list(SEEDS), "cases": cases}


if __name__ == "__main__":
    command = argparse.ArgumentParser(description=__doc__)
    command.add_argument("--write", action="store_true")
    args = command.parse_args()
    report = run()
    if args.write:
        REPORT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(REPORT.read_bytes()):
        raise SystemExit("Charged-partner clock receipt differs from the replay")
    print("Verified the original marked clock weights and the same-arrival partner tag readout.")

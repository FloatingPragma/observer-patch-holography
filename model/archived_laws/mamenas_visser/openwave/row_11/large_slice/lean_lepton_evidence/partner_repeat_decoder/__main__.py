"""Read three clear clock tags on the repeated matched-charge 10M return."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import binom

from ..neutral_partner_fidelity import OUT as CALIBRATION
from ..neutral_partner_fidelity import TOL, WORDS, axes, enroll, recorded_turns


REPORT = Path(__file__).with_name("receipt.json")
SHOTS = 2**22
SEEDS = (979361, 979369)
HORIZONS = (32, 64, 128, 256, 512, 1024, 2048)


def unlike_probability(clear, mark):
    return (1 - np.cos(clear - mark))/2


def phase_law(turn):
    """Verify both charge orders on the actual booked turn and retained maps."""
    circles, clear_gaps, stationary = axes(turn[:3, :3])
    partners, mark_gaps, _ = axes(turn[3:, 3:])
    neutral = np.column_stack((circles[:, 1], stationary, circles[:, 0]))
    angles = np.array([clear_gaps[1], 0, clear_gaps[0]])
    mark = np.r_[np.zeros(3), partners[:, 0]]
    for mode, direction in enumerate(neutral.T):
        clear = np.r_[direction, np.zeros(3)]
        orders = np.stack((np.outer(clear, mark), np.outer(mark, clear)))
        expected = [(1 + s*t*np.cos(angles[mode] - mark_gaps[0]))/8 for s, t in WORDS]
        for initial in orders:
            for (s, t), probability in zip(WORDS, expected, strict=True):
                shared = turn @ (initial + s*initial.T)/2
                returned = (shared + t*shared.T)/2
                amplitudes = np.einsum("dij,ij->d", orders.conj(), returned)
                np.testing.assert_allclose(np.einsum("d,dij->ij", amplitudes, orders),
                                           returned, atol=TOL, rtol=0)
                np.testing.assert_allclose(abs(amplitudes)**2, [probability]*2, atol=TOL, rtol=0)
                separate = [turn @ initial/2, s*turn @ initial.T/2]
                copied = [(arm + t*arm.T)/2 for arm in separate]
                weights = sum(abs(np.einsum("dij,ij->d", orders.conj(), arm))**2 for arm in copied)
                np.testing.assert_allclose(weights, [.125, .125], atol=TOL, rtol=0)
    return unlike_probability(angles, mark_gaps[0])


def predicted_phase_probability(estimates):
    return unlike_probability(np.r_[estimates[0, 1], 0, estimates[0, 0]], estimates[1, 0])


def likelihood(n, probabilities):
    return binom.pmf(np.arange(n+1), n, np.asarray(probabilities)[:, None])


def horizon(calibrated):
    for n in HORIZONS:
        accepted = []
        for predicted in calibrated:
            law = likelihood(n, predicted)
            decoder = law.argmax(axis=0)
            accepted.extend(law[i, decoder == i].sum() for i in range(3))
        if min(accepted) > .997:
            return n
    raise ValueError("The first booking does not calibrate the proposed three-tag read")


def count(n, actual, calibrated, rng, margin):
    decoder = likelihood(n, calibrated).argmax(axis=0)
    receipt = {}
    for name, p in (("retained", actual), ("copied_address", np.full(3, .5))):
        binomial = likelihood(n, p)
        exact = np.array([law[decoder == i].sum() for i, law in enumerate(binomial)])
        panels = []
        for label, law in enumerate(binomial):
            # The bins retain both terminal charge orders at every sign count.
            weights = np.rint(np.tile(law/2, (2, 1))*10**13).astype(np.int64)
            flat = weights.ravel()
            flat[np.argmax(flat)] += 10**13 - flat.sum()
            counts = rng.multinomial(SHOTS, flat/10**13).reshape(2, n+1)
            grouped = np.array([[row[decoder == j].sum() for j in range(3)] for row in counts])
            accepted = grouped[1].sum()
            success = grouped[1, label]/accepted
            error = sqrt(margin/(2*accepted)) + TOL
            assert abs(accepted/SHOTS - .5) <= sqrt(margin/(2*SHOTS)) + TOL
            assert abs(success - exact[label]) <= error
            panels.append({"charge_order_then_decoded_tag_counts": grouped.tolist(),
                           "transferred_classification_interval": np.round(
                               [max(0, success-error), min(1, success+error)], 12).tolist(),
                           "complete_histogram_sha256": sha256(counts.astype("<i8").tobytes()).hexdigest()})
        if name == "copied_address":
            np.testing.assert_allclose(exact.mean(), 1/3, atol=TOL, rtol=0)
        receipt[name] = {"exact_accuracy_by_offered_tag": np.round(exact, 12).tolist(),
                         "offered_tags": panels}
    return receipt


def run():
    stored = json.loads(CALIBRATION.read_bytes())
    _, _, _, booking = enroll()
    assert stored["booking"] == booking
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    margin = log(2*len(stored["dates"])*len(labs)*2*3*2/.01)
    appointments = []
    for (date, internal, gateway, _, turn), reference in zip(recorded_turns(booking), stored["dates"], strict=True):
        assert (date, internal, gateway) == (reference["sweep"], *reference["archive_first_internal_and_gateway_bytes"])
        calibrated = [predicted_phase_probability(np.asarray(values))
                      for values in reference["phase_estimates_rad_by_bank_sector_and_orbital"]]
        if date == 1:
            rounds = horizon(calibrated)
            assert rounds == 512
        actual = phase_law(turn)
        counts = [count(rounds, actual, cal, rng, margin) for cal, rng in zip(calibrated, labs, strict=True)]
        affinity = np.sqrt(actual[:, None]*actual) + np.sqrt((1-actual[:, None])*(1-actual))
        maximum = float(np.max(affinity[np.triu_indices(3, 1)]**rounds))
        if date > 1:
            assert maximum < .081
            assert all(tag["transferred_classification_interval"][0] > .985 for lab in counts
                       for tag in lab["retained"]["offered_tags"])
        appointments.append({"sweep": date, "recorded_sign_bytes": [internal, gateway],
                             "single_round_unlike_probabilities": np.round(actual, 12).tolist(),
                             "max_pair_normalized_coherence": round(maximum, 12), "labs": counts})
    return {"independent_calibrations_sha256": sha256(CALIBRATION.read_bytes()).hexdigest(),
            "rounds": rounds, "starts_per_setting": SHOTS, "seeds": list(SEEDS), "appointments": appointments}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        REPORT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(REPORT.read_bytes()):
        raise SystemExit("Repeated partner result differs from the saved replay")
    print("Verified three retained orbital tags, terminal charge orders and the copied-address control.")

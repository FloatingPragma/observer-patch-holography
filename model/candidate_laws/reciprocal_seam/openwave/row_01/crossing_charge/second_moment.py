"""Distinguish a duty-averaged unit charge from a sharp half response at the peer."""

import argparse
import json
from hashlib import sha256
from math import log, sqrt

import numpy as np

from .probe import HERE, STAGED, TRIALS, calibrated_turns, require

SEED = 202612020143


def run():
    crossing = json.loads((HERE / "results.json").read_text())
    require(crossing["earlier_staged_receipt_sha256"] == sha256(STAGED.read_bytes()).hexdigest(),
            "Crossing or signal source differs")
    turns, weights, _ = calibrated_turns()
    # At the stage half the amplitude weight has arrived at the peer.
    # The other half of the weight still has a vacuum at that peer.
    # Both pulses in a word act on the same staged stock before unwrite.
    ordered = turns[:, None] @ turns[None, :]
    coeffs = -np.outer(weights, weights)
    half_phase = np.arcsin(-0.25)
    calibrator = np.tile(np.exp(1j * half_phase * np.array([1, -1])), 12)
    conditions = []
    for arm, name in enumerate(("lower_charged", "upper_neutral", "sharp_half_calibrator")):
        if name == "sharp_half_calibrator":
            single = calibrator.imag
            double = np.outer(calibrator, calibrator).real
        else:
            code = 1 if name == "lower_charged" else 0
            single = turns[:, code, code].imag / 2
            double = (1 + ordered[:, :, code, code].real) / 2
        targets = ((-0.5, 0.5), (0, 0), (-0.5, 0.25))[arm]
        measured = {}
        rng = np.random.default_rng(np.random.SeedSequence([SEED, arm]))
        for label, scores, coeff, target in zip(("mean", "square"), (single, double),
                                               (weights, coeffs), targets, strict=True):
            require(abs(np.sum(scores*coeff) - target) <= 1e-12,
                    f"Computed {name} {label} differs from the source prediction")
            require(np.min(scores) >= -1-1e-13 and np.max(scores) <= 1+1e-13, "Unphysical pointer")
            plus = rng.binomial(TRIALS, np.clip((1+scores)/2, 0, 1))
            estimate = float(np.sum((2*plus/TRIALS-1)*coeff))
            radius = sqrt(2*np.sum(coeff**2) * log(12/0.01) / TRIALS)
            require(abs(estimate-target) < radius, f"Rejected {name} {label}")
            if label == "square" and name != "upper_neutral":
                rival = 0.25 if name == "lower_charged" else 0.5
                require(abs(estimate-rival) > radius, f"Unresolved {name} square")
            measured[label] = {"computed":target, "sampled":estimate, "halfwidth":radius,
                               "plus_counts_in_port_sign_order":plus.tolist()}
        conditions.append({"arm": name, "measured": measured})
    return {"seed": SEED, "draws_per_word": TRIALS, "sites_herald_source_peer": crossing["sites_herald_source_peer"],
            "pulse_order":"ports 0 through 11, positive then negative pi/6; both turns in one X path",
            "counts":"minus count equals 4096 minus plus count for every setting",
            "conditions":conditions}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run()
    if args.verify:
        require(result == json.loads((HERE / "squared-charge.json").read_text()), "Second-moment receipt differs")
        print("Verified native and reference first and second charge moments.")
    else:
        print(json.dumps(result, indent=2))

"""Check the sector-cut premise on the registered six-level update and two sent messages."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

from measure import HERE, measure_stars, require

RER = HERE.parents[6]
sys.path.insert(0, str(RER))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402


def run():
    with np.load(HERE / "contacts.npz") as data:
        stars = data["L2_stars"]
    index = int(np.flatnonzero(measure_stars(stars))[0])
    own, their, gate, _, *_ = map(int, stars[index, 0])
    p, q = gate % 16, gate // 16
    s, t = (own >> p) & 1, (their >> q) & 1
    require(
        s != t, "Controlled preparations must use a measured opposite-sector contact"
    )
    generators = law.generators(*law.port_vectors())
    s0, _ = law.SECTORS
    generator_residual = max(float(np.max(np.abs(g @ s0 - s0 @ g))) for g in generators)
    require(generator_residual == 0, "A port generator changes the recorded sector")
    # Sums, commutators and exponentials of these block-preserving generators
    # preserve both sectors at every allowed contrast. Check all gateway pairs at
    # the two settings the actual four-visit comparison uses.
    max_residual = 0.0
    for a in generators:
        for b in generators:
            for contrast in (0, math.sqrt(2)):
                unitary = law.seam_unitary(law.seam_terms(a, b), contrast)
                max_residual = max(
                    max_residual, float(np.max(np.abs(unitary @ s0 - s0 @ unitary)))
                )
    require(max_residual < 1e-12, "A registered booking mixes the two sectors")

    eye = np.eye(6, dtype=complex)
    changed = np.roll(eye, 3, axis=0)
    # One and the same array of independent uniform innovations is used in
    # each arm so an unchanged outside instrument gets the same sign word.
    seed = 19280371
    trials = 4096
    tape = np.random.default_rng(seed).random((trials, 4))
    active = law.seam_unitary(
        law.seam_terms(generators[p], generators[q]), math.sqrt(2)
    )
    summary = {}
    for name, operation in (
        ("native", eye),
        ("sector_exchange_before_first_contact", changed),
    ):
        histories = []
        for letter in (0, 1):
            source = np.repeat(
                (operation @ eye[:, 3 * s + letter])[None, :], trials, axis=0
            )
            receiver = np.repeat(eye[:, 3 * t][None, :], trials, axis=0)
            words = np.zeros(trials, np.uint8)
            for visit in range(4):
                inner = (source.conj() * receiver).sum(axis=1)
                pminus = (1 - np.abs(inner) ** 2) / 2
                marks = tape[:, visit] < pminus
                words |= marks.astype(np.uint8) << visit
                # The same selected material turn acts at the two endpoints.
                source[marks] = source[marks] @ active.T
                receiver[marks] = receiver[marks] @ active.T
            histories.append(words)
        summary[name] = {
            "word_histograms_by_letter": [
                np.bincount(w, minlength=16).tolist() for w in histories
            ],
            "number_of_different_paired_words": int(
                np.count_nonzero(histories[0] != histories[1])
            ),
            "first_receipt_negative_counts": [int((w & 1).sum()) for w in histories],
        }
    require(
        summary["native"]["number_of_different_paired_words"] == 0,
        "A native message crossed the cut",
    )
    require(
        summary["sector_exchange_before_first_contact"][
            "number_of_different_paired_words"
        ]
        > 0,
        "Changed law left the control insensitive",
    )
    return {
        "source": "first measured level-2 isolated central child, spoke zero, then reset its endpoint polarizations",
        "parent": index,
        "ports": [p, q],
        "measured_sectors": [s, t],
        "polarizations": ["first axis", "second axis"],
        "trials_per_arm": trials,
        "visits": 4,
        "shared_tape_seed": seed,
        "native_predicted_first_negative": [0.5, 0.5],
        "changed_predicted_first_negative": [0, 0.5],
        "one_way_gate_settings_checked": 288,
        "max_projector_generator_commutator": generator_residual,
        "max_projector_unitary_commutator": max_residual,
        "paired_counted_draws": summary,
        "candidate_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    target = HERE / "boundary.json"
    if args.write:
        with target.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    else:
        require(result == json.loads(target.read_bytes()), "Boundary readout changed")
    for name, row in result["paired_counted_draws"].items():
        print(
            name,
            row["first_receipt_negative_counts"],
            row["number_of_different_paired_words"],
        )

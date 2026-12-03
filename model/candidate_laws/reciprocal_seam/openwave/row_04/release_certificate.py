"""Identify the released weak excitation and test what forces quiet restoration."""

import argparse
from hashlib import sha256
from itertools import product
import json
import math

import sympy as sp

from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP

from . import exact_release
from .address_reference.experiment import sign_effects, strict_density
from .free_meter import HERE, check


def marginals(density):
    size = len(LOADS)
    left = sp.Matrix(size, size, lambda a, b: sum(density[a*size+i, b*size+i] for i in range(size)))
    right = sp.Matrix(size, size, lambda a, b: sum(density[i*size+a, i*size+b] for i in range(size)))
    return left, right


def certificates():
    exact_release.verify()
    size = len(LOADS)
    weak = (WEAK_UP, WEAK_DOWN)
    local_identity = sp.eye(size, cls=sp.SparseMatrix)
    local_embedding = local_identity[:, list(weak)]
    embedding = sp.kronecker_product(local_embedding, local_embedding)
    pair_sector = embedding * embedding.H
    complement = sp.eye(size**2) - pair_sector
    singlet = embedding * strict_density(0, 2) * embedding.H
    check(singlet == embedding * strict_density(2, 0) * embedding.H, "Orientation changes the pair")
    check(singlet.rank() == 1 and singlet * singlet == singlet, "Strict pair is not a ray")

    opposite = {
        axis: sp.kronecker_product(negative, positive) + sp.kronecker_product(positive, negative)
        for axis, (negative, _, positive) in sign_effects().items()
    }
    check(sum(opposite.values(), sp.zeros(size**2)) == pair_sector + 2*singlet,
          "The three observer comparisons do not identify the singlet")
    check(pair_sector.trace() == 4 and pair_sector * complement == sp.zeros(size**2),
          "The quiet control requires the orthogonal weak-pair sector")

    # Apply the same local weak randomization to both contacting sites.
    # The original pair's other endpoint may be a spectator.
    local_weak = local_embedding * local_embedding.H
    local_complement = local_identity - local_weak
    local_kraus = [local_complement] + [
        local_embedding[:, a] * local_embedding[:, b].H / sp.sqrt(2)
        for a, b in product(range(2), repeat=2)
    ]
    check(sum((k.H * k for k in local_kraus), sp.zeros(size)) == local_identity,
          "Incomplete quiet control")
    for load in range(3):
        sharp = sp.diag(*(int(x == load) for x in LOADS))
        check(sum((k.H * sharp * k for k in local_kraus), sp.zeros(size)) == sharp,
              "The control changed a sharp-load outcome")

    def quiet_control_on_one_end(left):
        pairs = ((a, local_identity) if left else (local_identity, a) for a in local_kraus)
        actions = [sp.kronecker_product(a, b) for a, b in pairs]
        return sum((k * singlet * k.H for k in actions), sp.zeros(size**2))

    erasure = quiet_control_on_one_end(left=True)
    check(erasure == quiet_control_on_one_end(left=False), "The quiet control depends on the touched end")
    check(erasure == pair_sector / 4 and marginals(erasure) == marginals(singlet),
          "The quiet control changed a one-site record on the formed pair")
    phase = sp.diag(*(1 if i != WEAK_DOWN else -1 for i in range(size)))
    turn = sp.kronecker_product(phase, sp.eye(size))
    phase_reversed = turn * singlet * turn.H
    check(marginals(phase_reversed) == marginals(singlet), "The phase control changed a marginal")

    arms = {}
    for name, density in {"native": singlet, "quiet_twirl": erasure,
                          "phase_reversal": phase_reversed}.items():
        acceptance = {axis: (effect * density).trace() for axis, effect in opposite.items()}
        both_weak = (pair_sector * density).trace()
        identified = (sum(acceptance.values()) - both_weak) / 2
        check(identified == (singlet * density).trace(), "Singlet probability differs")
        arms[name] = {"opposite_sign": {axis: str(probability) for axis, probability in acceptance.items()},
                      "both_weak": str(both_weak), "singlet": str(identified)}
    return arms


def archive_certificate():
    archive = (HERE / "core-meter.json").read_bytes()
    source = json.loads(archive)
    pairs = source["four_followups_formed_pairs"]
    repeats = source["independent_releases_per_axis"]
    full_axis_panel = [pairs*repeats, 0, 0]
    for axis in "XYZ":
        check(source["settings"][axis]["four_followups_formed"] == full_axis_panel,
              "At least one pair had a non-opposite sign")
    # For each pair, P(all opposite) <= ((1+2F)/3)^(3*repeats).
    # Allocate the error across pairs, allowing dependence between different pairs.
    confidence = 0.99
    lower = (3 * math.exp(math.log((1-confidence)/pairs) / (3*repeats)) - 1) / 2
    return {"archive_sha256": sha256(archive).hexdigest(), "formed_pairs": pairs,
            "further_contacts_per_endpoint": 2, "independent_preparations_per_axis": repeats,
            "opposite_sign_reads": 3*pairs*repeats, "joint_confidence": confidence,
            "singlet_probability_lower_bound_per_pair": math.floor(lower*10**6)/10**6}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    result = {"law": "Reciprocal Seam", "exact_observer_probabilities": certificates(),
              "level202_added_meter_readings": archive_certificate()}
    output = json.dumps(result, indent=2) + "\n"
    if cli.parse_args().verify:
        check(output == (HERE / "release-certificate.json").read_text(), "Certificate replay differs")
        print("Verified the singlet witness, exact quiet control and Level 202 confidence bound.")
    else:
        print(output, end="")

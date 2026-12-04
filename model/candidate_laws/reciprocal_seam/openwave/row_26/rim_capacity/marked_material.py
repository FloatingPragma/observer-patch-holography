"""Compare two equal-charge material messages on enrolled paths into the actual birth guards."""

import argparse
from fractions import Fraction
from functools import cache
from itertools import permutations
from math import factorial
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, swap_term
from .acquire import (
    ARCHIVE,
    GUARD,
    PRIVATE,
    OUTSIDE,
    KAPPA,
    MANIFESTS,
    HERE,
    agreement_book,
    coarse_rule,
    enrolled_graph,
    load,
    mounted_rows,
    require,
    outside_readers,
)
from ..agreed_records.replay import read_kernel
from .receipt_verification import verify_receipt

# Addresses chosen before the response comparison: the two mounted exterior
# readers, and one other exterior launch neighbour of each. The guard reads the tag.
PORTS = ((1597173358, OUTSIDE[0], GUARD), (1597173375, OUTSIDE[1], PRIVATE))
EXPOSURES = (0, 1, 2)
RED, GREEN, NEUTRAL = 1, 2, 4

MEASURED_FIELDS = {"contrast_gain_by_guard_load[][]"} | {
    f"conditional_guard_profiles.{guard}.{field}[]"
    for guard in (GUARD, PRIVATE)
    for field in ("agree", "disagree", "per_unit_agreement", "ordinary", "held", "held_minus_ordinary")
}


def verify(result, path=HERE / "marked-material.json"):
    verify_receipt(path, result, MEASURED_FIELDS, abs_tol=2e-16)


@cache
def generator(guard, marker, bonds):
    initial = (marker, NEUTRAL, guard)
    configurations = sorted(set(permutations(initial)))
    idx = {key: i for i, key in enumerate(configurations)}
    H = np.zeros((len(idx), len(idx)))

    def fluxes(q):
        # On a tree Gauss increments from the input are unique for each stock
        # arrangement. An oriented edge points away from the launch end.
        return (
            CHARGE_THIRDS[q[0]] - CHARGE_THIRDS[initial[0]],
            CHARGE_THIRDS[initial[2]] - CHARGE_THIRDS[q[2]],
        )

    for q, i in idx.items():
        for j in bonds:
            F = fluxes(q)
            term = swap_term(q[j], q[j + 1], F[j])
            nxt = list(q)
            nxt[j : j + 2] = (term.left, term.right)
            nxt = tuple(nxt)
            require(
                term.amplitude == 1
                and term.flux == fluxes(nxt)[j]
                and F[1 - j] == fluxes(nxt)[1 - j],
                "Moved an unobserved charge pointer",
            )
            H[i, i] += KAPPA * (load(q[j]) - load(q[j + 1])) ** 2 + 0.5
            H[idx[nxt], i] -= 0.5
    require(np.array_equal(H, H.T), "Asymmetric material generator")
    receipt = np.array([int(q[2] == RED) - int(q[2] == GREEN) for q in configurations])
    return H, receipt, idx[initial]


@cache
def transfer(guard, marker, bonds):
    H, receipt, source = generator(guard, marker, bonds)
    start = np.eye(len(H))[:, source]
    levels, vecs = np.linalg.eigh(H)
    out = []
    for t in EXPOSURES:
        psi = expm(-1j * t * H) @ start
        diagonal = vecs @ (np.exp(-1j * t * levels) * (vecs.T @ start))
        require(
            np.max(abs(psi - diagonal)) < 3e-13,
            "Two material exposure integrations differ",
        )
        out.append(float(receipt @ (abs(psi) ** 2)))
    return np.array(out)


def coefficients(guard, marker):
    # H consists of exact half-integers. Use 2H so every commutator here
    # is integer arithmetic; the two diagonal readouts cancel at zero time.
    H, receipt, start = generator(guard, marker, (0, 1))
    two = (2 * H).astype(int)
    require(np.array_equal(two, 2 * H), "Generator needs a new exact denominator")
    two = two.astype(object)
    op = np.diag(receipt).astype(object)
    result = []
    for n in range(7):
        if n % 2 == 0:
            result.append(
                Fraction((-1) ** (n // 2) * int(op[start, start]), 2**n * factorial(n))
            )
        op = two @ op - op @ two
    return np.array(result, dtype=object)


def readout(archive):
    require(
        CHARGE_THIRDS[RED] == CHARGE_THIRDS[GREEN], "The launch changed electric charge"
    )
    _, _, digest = outside_readers()
    require(digest == read_kernel()["digest"], "Different prepared stock channels")
    all_cuts = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        peers = enrolled_graph(row)
        owners, words, _, _ = agreement_book(row, coarse_rule())
        for far, outer, guard in PORTS:
            require(
                far not in owners
                and outer not in owners
                and guard in owners
                and outer in peers(far).values()
                and guard in peers(outer).values(),
                "Changed named probe path",
            )
        all_cuts.append((owners, words))
    require(all_cuts[0] == all_cuts[1], "Changed source Book")
    owners, accepted = all_cuts[0]

    def gains(bonds):
        return [
            (transfer(q, RED, bonds) - transfer(q, GREEN, bonds)) / 2 for q in range(7)
        ]

    fine = gains((0, 1))
    for open_bonds in ((0,), (1,)):
        require(
            np.max(abs(np.array(gains(open_bonds)))) < 1e-13,
            "Tag crossed the closed port",
        )
    conditional = [fine[0], np.mean(fine[1:6], axis=0), fine[6]]
    profiles = {}
    for _, _, guard in PORTS:
        index = owners.index(guard)
        means = {}
        for same in (False, True):
            chosen = [
                (word, w)
                for word, (sign, w) in accepted.items()
                if (sign[0] == sign[1]) == same
            ]
            total = sum(w for word, w in chosen)
            weights = [
                Fraction(sum(w for word, w in chosen if word[index] == value), total)
                for value in (0, 1, 2)
            ]
            means[same] = sum(
                float(w) * v for w, v in zip(weights, conditional, strict=True)
            )
        slope = means[True] - means[False]
        ordinary = means[False] + 6 / 11 * slope
        held = means[False] + 25 / 44 * slope
        profiles[guard] = dict(
            agree=means[True].tolist(),
            disagree=means[False].tolist(),
            per_unit_agreement=slope.tolist(),
            ordinary=ordinary.tolist(),
            held=held.tolist(),
            held_minus_ordinary=(held - ordinary).tolist(),
        )
    require(
        max(abs(v) for v in profiles[PRIVATE]["per_unit_agreement"]) < 1e-13
        and abs(profiles[GUARD]["per_unit_agreement"][-1]) > 1e-5
        and max(abs(p["per_unit_agreement"][0]) for p in profiles.values()) < 1e-13,
        "Source or comparison guard lost its contrast",
    )
    jets = [(coefficients(q, RED) - coefficients(q, GREEN)) / 2 for q in range(7)]
    averaged = [jets[0], sum(jets[1:6]) / 5, jets[6]]
    require(
        all(j[0] == j[1] == 0 and j[2] == averaged[0][2] > 0 for j in averaged)
        and averaged[0][3] == averaged[2][3] != averaged[1][3],
        "Short-time clock discriminator failed",
    )
    return dict(
        manifest_sha256=MANIFESTS,
        wasm_sha256=digest,
        paths=PORTS,
        exposures=EXPOSURES,
        launch=["red", "green"],
        response_coefficients_t0_t2_t4_t6_by_guard_load=[
            [str(v) for v in j] for j in averaged
        ],
        contrast_gain_by_guard_load=[v.tolist() for v in conditional],
        conditional_guard_profiles=profiles,
        closed_bond_gain_abs_bound=1e-13,
        scope="Commissioned two-bond native material generator after the opened births on matched copies. Only the named two bonds are exposed. This colour transfer is a material comparison in booked exposures, not a proper-distance measurement.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = readout(args.archive)
    if args.verify:
        verify(result)
        print(
            "Verified two colour launches, their source-dependent difference, the control guard and blocked paths."
        )
    else:
        print(json.dumps(result, indent=2))

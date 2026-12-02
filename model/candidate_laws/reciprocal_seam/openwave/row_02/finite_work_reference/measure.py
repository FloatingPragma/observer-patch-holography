"""Compare a six-pulse weak turn with a finite, isolated work reservoir."""

import argparse
from fractions import Fraction
from functools import cache
import hashlib
import json
from math import ceil, cos, log, pi
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP
from tools.strict_json import load
from ....v3.thermal_probes.work.work_probe import INITIAL_WEIGHT, MAX_WEIGHT
from ...receipts import matches
from ...row_01.regional_moments import PAULI, calibrated_turns
from ...row_04.free_meter import effects
from ..common_port import strict_components
from ..herald import quiet_return, require


HERE = Path(__file__).resolve().parent
LEVELS = MAX_WEIGHT + 1
SINGLET = np.array([0, 1, -1, 0]) / np.sqrt(2)
SIGNS = np.array([-1, 0, 1])
SEED = 202612020206


@cache
def release():
    """Reconstruct both native strict columns and their post-formation services."""
    core_path = HERE.parent / "core-bookings.json"
    core = load(core_path)
    digest = hashlib.sha256(core_path.read_bytes()).hexdigest()
    require(digest == load(HERE.parent / "herald.json")["input_receipt_sha256"],
            "Source booking receipt differs")
    require(core["level"] == 202 and core["four_quiet_contact_formations"] == 21,
            "Unexpected native preparation")
    singlet = sp.Matrix([0, 1, -1, 0]) / sp.sqrt(2)
    quiet_columns = quiet_return()
    pairs = core["selected_pairs"]
    require([p["formation_loads"] for p in pairs] == [[2, 0], [0, 2]], "Strict inputs differ")
    for pair in pairs:
        order = [DOUBLE if load == 2 else VACANT for load in pair["formation_loads"]]
        collar = strict_components(*order)
        density = sum((v * v.H for v in collar.values()), sp.zeros(4))
        require(density == singlet * singlet.H, "Released stock pair differs from singlet")
        for history in pair["later_contacts_by_endpoint"]:
            require(len(history) == 2 and all(
                item["rank"] > pair["formation_rank"] and item["decision"] == "quiet"
                and item["own_load"] == 1 and abs(item["own_load"] - item["peer_load"]) < 2
                for item in history), "Unexpected post-formation service")
    return {"core_bookings_sha256": digest, "level": core["level"],
            "endpoint_offsets": [p["endpoints"] for p in pairs],
            "verified_quiet_basis_columns": quiet_columns}


@cache
def apparatus():
    commands, _, charges = calibrated_turns()
    require(charges[4:6] == [0, -3], "Weak charge assignment changed")
    turn = np.linalg.matrix_power(commands[2], 6)  # port 1, positive
    require(np.max(abs(np.diag(turn))) < 1e-12 and
            np.allclose(turn.conj().T @ turn, np.eye(2)), "Word does not reverse both Z signs")
    target = np.kron(turn, np.eye(2)) @ SINGLET
    rotation = np.array([[np.trace(a @ turn @ b @ turn.conj().T).real / 2
                          for b in PAULI] for a in PAULI])
    weak = np.ix_([WEAK_UP, WEAK_DOWN], [WEAK_UP, WEAK_DOWN])
    meters = [[effect[weak] for effect in meter] for meter in effects()]
    # Axes of the two stations, then the two outcomes, then the matrix indices.
    joint = np.array([[[[np.kron(a, b) for b in second] for a in first]
                       for second in meters] for first in meters])
    return turn, target, rotation, joint


def ceiling(gap):
    """Maximum reference fidelity over independent weight states and isolated unitaries."""
    if gap == 0:
        return 1.
    if abs(gap) > MAX_WEIGHT or gap != int(gap):
        return 0.
    length = MAX_WEIGHT // abs(int(gap)) + 1
    return cos(pi / (length + 1)) ** 2


def sine_weight(gap):
    """Prepare an attaining weight. Use the registered sharp rung when no shift is needed or available."""
    if gap == 0 or abs(gap) > MAX_WEIGHT or gap != int(gap):
        return np.eye(LEVELS)[INITIAL_WEIGHT]
    chain = np.arange(0, LEVELS, abs(int(gap)))
    state = np.zeros(LEVELS)
    state[chain] = np.sin(np.arange(1, len(chain) + 1) * pi / (len(chain) + 1))
    return state / np.linalg.norm(state)


def resonant_gate(gap):
    """Act on (stock, weight); the lower stock costs gap times the rung spacing."""
    turn = apparatus()[0]
    if gap == 0:
        return np.kron(turn, np.eye(LEVELS))
    gate = np.eye(2 * LEVELS, dtype=complex)
    if abs(gap) > MAX_WEIGHT or gap != int(gap):
        return gate
    gap = int(gap)
    for rung in range(LEVELS):
        destination = rung - gap
        if not 0 <= destination < LEVELS:
            continue
        block = [rung, LEVELS + destination]
        gate[np.ix_(block, block)] = turn
    return gate


def read(gate, weight):
    """Return all weight and two-station probabilities plus independently computed fidelities."""
    _, target, rotation, joint = apparatus()
    source = np.einsum("ab,ij,cd->aibcjd", SINGLET.reshape(2, 2), weight,
                       SINGLET.reshape(2, 2)).reshape(2 * LEVELS, 2, 2 * LEVELS, 2)
    final = np.einsum("xs,sbtc,yt->xbyc", gate, source, gate.conj(), optimize=True)
    final = final.reshape(2, LEVELS, 2, 2, LEVELS, 2)
    by_rung = np.einsum("akbckd->kabcd", final).reshape(LEVELS, 4, 4)
    probabilities = np.einsum("kij,abuvji->abuvk", by_rung, joint, optimize=False).real
    require(np.min(probabilities) >= -1e-12 and
            np.allclose(probabilities.sum(axis=(2, 3, 4)), 1, atol=1e-12, rtol=0),
            "Incomplete two-station law")
    correlations = np.einsum("abuvk,u,v->ab", probabilities, SIGNS, SIGNS)
    fidelity = (1 - np.sum(rotation * correlations)) / 4
    direct = np.vdot(target, by_rung.sum(axis=0) @ target).real
    require(abs(fidelity - direct) < 1e-12, "Detector and reference projection disagree")
    return probabilities, float(fidelity)


def rounded(value):
    return (np.round(value, 12) + 0.).tolist()


def panel(gap):
    """Emit every X/Y/Z pair, both three-outcome signs and the measured final rung."""
    gate = resonant_gate(gap)
    weight = sine_weight(gap)
    arms = {"coherent": np.outer(weight, weight), "dephased": np.diag(weight**2)}
    for rung in range(LEVELS):
        ket = np.eye(LEVELS)[rung]
        arms[f"sharp_{rung}"] = np.outer(ket, ket)
    return {name: read(gate, density) for name, density in arms.items()}


def trials(rotation):
    """One-sided Hoeffding error at the midpoint for either simple decision."""
    gap = 1 - ceiling(1)
    return ceil(log(100) * abs(rotation).sum()**2 / (2 * gap**2))


def sample(probabilities, rotation, birth, arm):
    weights = abs(rotation)
    weights[weights < 1e-12] = 0  # exact equatorial half-turn has no xz or yz terms
    norm = float(weights.sum())
    settings = weights / norm
    joint = settings[:, :, None, None, None] * probabilities
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, birth, arm])))
    draws = rng.choice(joint.size, trials(rotation), p=np.maximum(joint.ravel(), 0))
    bins = np.bincount(draws, minlength=joint.size).reshape(joint.shape)
    scores = np.sign(rotation)[:, :, None, None] * np.outer(SIGNS, SIGNS)
    mean = float(np.sum(bins.sum(axis=-1) * scores) / len(draws))
    return {"draws": len(draws), "estimated_fidelity": round((1 - norm * mean) / 4, 12),
            "positive_scores": int(bins.sum(axis=-1)[scores > 0].sum()),
            "negative_scores": int(bins.sum(axis=-1)[scores < 0].sum()),
            "zero_scores": int(bins.sum(axis=-1)[scores == 0].sum()),
            "all_729_counts_u32_le_sha256": hashlib.sha256(bins.astype("<u4").tobytes()).hexdigest()}


def summary():
    source = release()
    rows = []
    for gap in (0, *range(1, LEVELS), LEVELS, .5):
        results = panel(gap)
        coherent_fidelity = results["coherent"][1]
        require(abs(coherent_fidelity - ceiling(gap)) < 1e-12, "Bound not attained")
        rows.append({"gap_rungs": gap, "optimal_fidelity": rounded(coherent_fidelity),
                     "dephased_fidelity": rounded(results["dephased"][1]),
                     "sharp_fidelity_by_initial_rung": [
                         rounded(results[f"sharp_{i}"][1]) for i in range(LEVELS)]})
    def weight_signs(results):
        joint = results[f"sharp_{INITIAL_WEIGHT}"][0][2, 2]
        return [{"candidate_sign": int(SIGNS[i]), "partner_sign": int(SIGNS[j]),
                 "final_weight": int(k), "probability": round(float(joint[i, j, k]), 12)}
                for i, j, k in zip(*np.where(joint > 1e-12), strict=True)]

    plus, minus = panel(1), panel(-1)
    rotation = apparatus()[2]
    ket = sine_weight(1)
    powered = np.kron(apparatus()[0], np.eye(LEVELS))
    native_readings = read(powered, np.outer(ket, ket))[0]
    sampled = [{"powered_turn": sample(native_readings, rotation, i, 0),
                "isolated_one_rung": sample(plus["coherent"][0], rotation, i, 1)}
               for i in range(len(source["endpoint_offsets"]))]
    return {"source": source, "positive_port": 1, "pulse_count": 6,
            "rungs": LEVELS, "ceiling_and_attaining_gates": rows,
            "sharp_initial_rung": INITIAL_WEIGHT,
            "sharp_ZZ_readings": {"gap_plus_one": weight_signs(plus),
                                  "gap_minus_one": weight_signs(minus)},
            "one_percent_one_sided_error": {
                "rotation_absolute_coefficient_sum": round(float(abs(rotation).sum()), 12),
                "ideal_vs_every_nonzero_gap_fidelity_threshold": round((1 + ceiling(1)) / 2, 12),
                "independent_preparations": trials(rotation)},
            "sampler": {"generator": "PCG64", "seed": SEED, "by_birth": sampled}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    opts = parser.add_mutually_exclusive_group()
    opts.add_argument("--verify", action="store_true")
    opts.add_argument("--outcomes", metavar="GAP",
                      help="Emit complete probabilities for one signed gap in weight rungs.")
    args = parser.parse_args()
    if args.outcomes is not None:
        release()
        try:
            gap = Fraction(args.outcomes)
        except (ValueError, ZeroDivisionError):
            parser.error("GAP must be a finite decimal or rational number")
        tables = {name: rounded(probabilities) for name, (probabilities, _) in panel(gap).items()}
        print(json.dumps({"gap_rungs": args.outcomes, "axes": ["X", "Y", "Z"],
                          "outcomes": ["minus", "outside", "plus"],
                          "index_order": ["candidate_axis", "partner_axis", "candidate_outcome",
                                          "partner_outcome", "final_rung"], "tables": tables}))
    elif args.verify:
        require(matches(HERE / "receipt.json", summary()), "Receipt differs")
        print("Finite work-reference receipt verified")
    else:
        print(json.dumps(summary(), indent=2))


if __name__ == "__main__":
    main()

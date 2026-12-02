"""Early partner Z and unreserved release Z on two recorded strict formations.

From the RER checkout run python -m
model.candidate_laws.reciprocal_seam.openwave.row_02.herald --verify.
"""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, charged_write
from tools.strict_json import load
from ..receipts import matches
from .common_port import strict_components


HERE = Path(__file__).resolve().parent
OUTCOMES = ("lower", "upper", "outside")
NAMES = ("formed", "product_of_marginals")
SEED = 202612020219
REPEATS = 1024


def require(condition, message):
    if not condition:
        raise ValueError(message)


def quiet_operator():
    """Evaluate the unwrite following the quiet contrast guard on all 49 columns."""
    inputs = list(product(range(len(LOADS)), repeat=2))
    columns = [charged_write(left, right) for left, right in inputs]
    labels = sorted(set().union(*columns))
    write = sp.SparseMatrix(len(labels), len(inputs), {
        (labels.index(label), col): value
        for col, column in enumerate(columns) for label, value in column.items()
    })
    quiet = [i for i, (_, contrast, _, _) in enumerate(labels) if abs(contrast) < 2]
    retained = write.extract(quiet, list(range(len(inputs))))
    perfect_return = sp.diag(*(int(abs(LOADS[l] - LOADS[r]) < 2) for l, r in inputs))
    require(write.H * write == sp.eye(len(inputs)), "Blank write fails isometry")
    restoration = retained.H * retained
    require(restoration == perfect_return, "Quiet return acts on the code")
    # A linear identity on the entire quiet subspace tensored with any
    # spectator identity leaves each matrix unit (and its coherences) intact.
    return restoration


def quiet_return():
    return int(quiet_operator().trace())


def single_pair_laws(order):
    components = strict_components(*order)
    rho = sum((v * v.H for v in components.values()), sp.zeros(4))
    # strict_components extracts the *entire* strict support in the order
    # (up, down) per site. The outside-weak effect vanishes on that support.
    marginals = [sp.Matrix(2, 2, lambda i, j: sum(rho[2*i+k, 2*j+k] for k in range(2))),
                 sp.Matrix(2, 2, lambda i, j: sum(rho[2*k+i, 2*k+j] for k in range(2)))]
    effects = [sp.diag(0, 1), sp.diag(1, 0), sp.zeros(2)]
    laws = {}
    for name, source in zip(NAMES, (rho, sp.kronecker_product(*marginals)), strict=True):
        rows = []
        for herald in effects:
            # Higher-address partner reads first. The lower-address candidate
            # undergoes only quiet services before its unreserved Z release.
            projector = sp.kronecker_product(sp.eye(2), herald)
            branch = projector * source * projector
            rows.append([sp.trace(branch * sp.kronecker_product(candidate, sp.eye(2)))
                         for candidate in effects])
        laws[name] = sp.Matrix(rows)
    formed, sham = laws.values()
    require(formed == sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / 2, "Herald fails")
    marginal = sp.Matrix([sp.S.Half, sp.S.Half, 0])
    require(sham == marginal * marginal.T, "Sham correlation survived")
    for law in laws.values():
        require(law * sp.ones(3, 1) == law.T * sp.ones(3, 1) == marginal, "Local rates changed")
    return laws


def probabilities_and_draws(first, second, arm):
    """Sample both sequential instruments, retaining all outcomes of both births."""
    # The two sources were disjoint sharp formations. Quiet returns preserve
    # their product across later ordinary contacts, including common neighbours.
    joint = sp.kronecker_product(first, second)
    require(sum(joint) == 1, "Unnormalized two-pair law")
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([SEED, arm])))
    panels = np.zeros((REPEATS, 4), dtype=np.uint8)  # herald A,B then release A,B
    for pair, law in enumerate((first, second)):
        weights = [sum(law.row(i)) for i in range(3)]
        panels[:, pair] = rng.choice(3, REPEATS, p=np.array(weights, dtype=float))
        for h, weight in enumerate(weights):
            selected = panels[:, pair] == h
            if weight:
                probabilities = np.array(list(law.row(h) / weight), dtype=float)
                panels[selected, 2+pair] = rng.choice(3, int(selected.sum()), p=probabilities)
            else:
                require(not selected.any(), "Generated impossible herald")
    count = np.bincount(np.ravel_multi_index(panels.T, (3,)*4), minlength=81).reshape(9, 9)
    result = {}
    for a, b in product(range(3), repeat=2):
        h = 3*a+b
        weight = sum(joint.row(h))
        if not weight:
            require(count[h].sum() == 0, "Zero-probability herald occurred")
            continue
        conditional = joint.row(h) / weight
        observed = count[h]
        require(all(not n or p > 0 for n, p in zip(observed, conditional)), "Forbidden release")
        release = {}
        for u, v in product(range(3), repeat=2):
            index = 3*u+v
            if conditional[index]:
                release[f"{OUTCOMES[u]},{OUTCOMES[v]}"] = {
                    "conditional_probability": str(conditional[index]), "observed": int(observed[index])}
        result[f"{OUTCOMES[a]},{OUTCOMES[b]}"] = {
            "herald_probability": str(weight), "observed": int(observed.sum()), "release": release}
    require(sum(r["observed"] for r in result.values()) == REPEATS, "Missing preparation")
    return {"one_pair_joint_probability": [[str(x) for x in first.row(i)] for i in range(3)],
            "unconditioned_lower_at_release_per_candidate": {
                "probability": "1/2", "observed_by_birth": (panels[:, 2:] == 0).sum(axis=0).tolist()},
            "cohorts": result, "outside_in_any_record": int(np.any(panels == 2, axis=1).sum()),
            "all_ordered_four_byte_records_sha256": sha256(panels.tobytes()).hexdigest()}


def run():
    quiet_columns = quiet_return()
    core_path = HERE / "core-bookings.json"
    core = load(core_path)
    require((core["level"], core["source_radius_all_gateways"], core["four_quiet_contact_formations"])
            == (202, 64, 21), "Unexpected source population")
    pairs = core["selected_pairs"]
    require(len(pairs) == 2 and len({site for p in pairs for site in p["endpoints"]}) == 4,
            "Expected two disjoint formations")
    emitted = []
    for pair in pairs:
        require(pair["endpoints"][0] < pair["endpoints"][1], "Endpoint order differs")
        require(sorted(pair["formation_loads"]) == [0, 2], "Expected strict 0,2 input")
        for history in pair["later_contacts_by_endpoint"]:
            require(len(history) == 2 and all(c["rank"] > pair["formation_rank"] and c["own_load"] == 1
                                              and c["decision"] == "quiet" for c in history),
                    "Expected two later quiet contacts per endpoint")
        emitted.append(single_pair_laws([DOUBLE if x == 2 else VACANT for x in pair["formation_loads"]]))

    return {
        "law": "Reciprocal Seam v3",
        "input_receipt": "core-bookings.json", "input_receipt_sha256": sha256(core_path.read_bytes()).hexdigest(),
        "native_address_offset_base": core["native_address_offset_base"],
        "population": "Two preselected disjoint births of the 21 with two later services at each endpoint in the registered Level 202 radius-64 neighborhood.",
        "selected_births_and_quiet_contacts": pairs,
        "apparatus": "Add a local projective weak Z meter at the higher-address partner immediately after its strict repair. Use the same aligned three-outcome Z analyzer at the lower-address original endpoint after all ordinary primary services, before terminal bookings. Each arm retains every repeat and compares both addressed reports.",
        "quiet_return": f"The exact seven-level write followed by the quiet contrast guard and unwrite equals the identity on all {quiet_columns} quiet basis columns and zero on strict columns. Tensoring this identity with the spectator identity preserves the conditioned branch through each listed contact.",
        "controls": "Each formed source is contracted from its native strict write, tracing its collar. The sham independently replaces each pair by the product of its own two marginals before the early measurement.",
        "sampler": {"numpy_bit_generator": "PCG64", "seed_sequence": [SEED, "arm_index"],
                    "arm_order": list(NAMES), "independent_matched_preparations_per_arm": REPEATS},
        "outcome_order": list(OUTCOMES),
        "reading_order": "Single-pair matrix rows are partner heralds; columns are candidate releases. In cohort labels the two readings follow selected birth order. Unlisted outcomes have exact probability and observed count zero.",
        "arms": {name: probabilities_and_draws(emitted[0][name], emitted[1][name], i)
                 for i, name in enumerate(NAMES)},
        "scope": "The sharp contacts are archived. The two-time Z readings are newly simulated on matched preparations. A Z-diagonal anticorrelated mixture also passes this test. The released weak component remains localized at its original endpoint on this finite primary interval. Charge in SI, energy, generation and transport require further measurements.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        require(matches(HERE / "herald.json", result), "Herald receipt differs")
        print("Herald receipt verified")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()

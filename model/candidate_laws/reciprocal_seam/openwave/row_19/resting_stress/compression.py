"""Reversible displacement, product-reference calibration and two-position work on seam 1–3."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ...row_02.common_port import strict_components
from ...row_02.tagged_energy import transducer
from ....thermal_probes.work.work_probe import MAX_WEIGHT, instrument, observed, trial
from ..overlap_meter import CORRELATED, FAIR, INPUT, audit, mean

HERE = Path(__file__).resolve().parent
RESULT = HERE / "compression.json"
SEAM = (1, 3)
WEAK = (WEAK_UP, WEAK_DOWN)
WORD_ORDER = [(0, 0), (1, 0), (0, 1), (1, 1)]  # observed loads at 1 and 3


def check(ok, message):
    if not ok:
        raise ValueError(message)


def summarize(values):
    independent, correlated = (mean(values, weights) for weights in (FAIR, CORRELATED))
    return {"words": [str(v) for v in values], "independent": str(independent),
            "three_quarters": str(correlated), "change": str(correlated - independent)}


def histories():
    source = audit()
    with np.load(INPUT, allow_pickle=False) as dataset:
        graph, runs = dataset["graph"].tolist(), dataset["rows"].copy()
    registry = [observed(lambda node, run=run: (graph[node], run[node])) for run in runs]
    for history, loads in zip(registry, WORD_ORDER, strict=True):
        for i, owner in enumerate(SEAM):
            records = history(owner)[2]
            contacts = [e for e in records if e[1] == SEAM[1 - i]]
            expected = (loads[i], loads[1 - i], 0)
            check(len(contacts) == 1 and contacts[0][2:] == expected,
                  "Joint terminal loads differ from their reciprocal quiet receipt")
            check(history(owner)[1] == loads[i], "Wrong terminal loading")
    return source, graph, registry


def relocations(graph, registry):
    # All one-seam movements that separate these two addresses, using a seam
    # mutually enrolled throughout the four preparations.
    accepted, rejected = [], []
    for moving, fixed in (SEAM, SEAM[::-1]):
        for outer in sorted(set(graph[moving]) - {fixed}):
            reasons = []
            if outer in graph[fixed]:
                reasons.append("still neighbours")
            if not all(any(e[1] == outer for e in h(moving)[2]) for h in registry):
                reasons.append("unserved in at least one arm")
            if reasons:
                rejected.append({"from_to": [moving, outer], "reason": reasons})
                continue
            shipped = []
            for history in registry:
                sites = [moving, outer]
                loads = tuple(history(s)[1] for s in sites)
                energy = instrument(history, sites)
                readings = {}
                for model in ("site", "bond"):
                    stroke = trial(loads, ["swap"], energy, model)
                    check(tuple(stroke["final_loads"]) == loads[::-1], "Displacement was blocked")
                    readings[model] = stroke["weight_half_units"]
                controls = [trial(q, ["swap"], energy, "bond")["weight_half_units"]
                            for q in ((0, 2), (2, 0))]
                shipped.append({"loads_before": list(loads), "source_weights_half_gaps": readings,
                                "bond_controls_02_20_half_gaps": controls})
            accepted.append({"fixed": fixed, "from_to": [moving, outer], "by_word": shipped})
    check(len(accepted) == 3 and len(rejected) == 1, "One-step displacement census changed")
    return {"complete_one_step_routes": accepted, "unavailable_routes": rejected}


def word11_and_controls(history):
    # On the two separate birth seams, use the actual strict columns and retain
    # both collar labels. At release their untouched partners are distinct.
    locals_, partners = [], []
    for owner in SEAM:
        births = [e for e in history(owner)[2] if e[4]]
        check(len(births) == 1, "Missing unique strict birth")
        _, partner, own, other, _ = births[0]
        partners.append(partner)
        input_pair = [DOUBLE if q == 2 else VACANT for q in (own, other)]
        pieces = strict_components(*input_pair).values()
        birth = sum((v * v.H for v in pieces), sp.zeros(4))
        locals_.append(sp.Matrix(2, 2, lambda i, j: sum(birth[2*i+k, 2*j+k] for k in range(2))))
    check(len(set((*SEAM, *partners))) == 4, "The joints are not independent birth factors")
    joint = sp.kronecker_product(*locals_)
    # Four ordinary independent weak basis inputs provided to the apparatus.
    basis = [sp.eye(4)[:, j] for j in range(4)]
    controls = [v * v.H for v in basis]
    check(joint == sum(controls, sp.zeros(4))/4, "Blinded-source input differs from product calibration")
    native = strict_components(VACANT, DOUBLE)
    singlet = sum((v * v.H for v in native.values()), sp.zeros(4))
    triplet = sp.eye(4) - singlet
    check(singlet * singlet == singlet and sp.trace(singlet) == 1 and
          sp.trace(triplet * joint) == sp.Rational(3, 4), "Wrong singlet/triplet response")
    return joint, controls, singlet, triplet, partners


def product_test(joint, controls):
    gate, _, empty = transducer()
    panels = {}
    for label, sign in (("charged", 1), ("orthogonal", -1)):
        collar = sp.Matrix([1, sign])/sp.sqrt(2)

        def cost(rho):
            initial = sp.diag(sp.zeros(1), sp.kronecker_product(collar*collar.H, rho))
            final = gate*initial*gate.H
            check(gate*final*gate.H == initial and sp.trace(final) == 1, "Unmeasured cycle failed")
            return F((empty.H*final*empty)[0])

        readings = [cost(rho) for rho in controls]
        prediction, held = sum(readings)/4, cost(joint)
        check(prediction == held, "Independent ordinary preparations fail to predict the joint response")
        panels[label] = {"product_probabilities_up_up_up_down_down_up_down_down": [str(x) for x in readings],
                         "mean_reference_prediction": str(prediction), "direct_word_11_probability": str(held),
                         "work_spent_gaps": summarize([0, 0, 0, held])}
    return panels


def stroke(position, weight, cost):
    """In half-gap weight units, with one labelled actuator step each way."""
    target = weight + (1 if position else -1) * 2 * cost
    return (1 - position, target) if 0 <= target <= MAX_WEIGHT else (position, weight)


def exhaustive_cycle(lam):
    # Use {singlet, three triplets} as the joint-weak basis. Else retain
    # every product stock basis vector, so the complete dimension remains 49.
    costs = [LOADS[i] + LOADS[j] for i, j in product(range(7), repeat=2)
             if i not in WEAK or j not in WEAK]
    costs += [2, *([2 + lam] * 3)]
    check(len(costs) == 49 and min(costs) >= 0, "Negative opening energy or missing stock")
    total, blocked = 0, 0
    for cost, c, w in product(costs, range(2), range(MAX_WEIGHT + 1)):
        y, v = stroke(c, w, cost)
        check(stroke(y, v, cost) == (c, w) and v + 2*y*cost == w + 2*c*cost,
              "Actuator or its weight fails exact return or balance")
        blocked += (y == c)
        total += 1
    return {"joint_basis_position_weight_inputs": total, "blocked_at_a_weight_limit": blocked,
            "cost_eigenvalues_gaps_multiplicities": dict(sorted(Counter(costs).items()))}


def compression(joint, controls, singlet, triplet):
    panels = {}
    for lam in (-1, 0, 1):
        operator = 2*sp.eye(4) + lam*triplet
        control_means = [F(sp.trace(operator*rho)) for rho in controls]
        held = F(sp.trace(operator*joint))
        check(held == sum(control_means)/4 and sp.trace(operator*singlet) == 2,
              "Changed ordinary calibration or held-out prediction")
        # The full pointer law resolves every weight landing, even when the
        # singlet and triplet cause the same shift. The input weight has 4 gaps.
        all_words = []
        for loads in WORD_ORDER:
            terms = [(sum(loads), F(1))] if loads != (1, 1) else [(2, F(1,4)), (2+lam, F(3,4))]
            landings = Counter()
            for cost, prob in terms:
                end, weight = stroke(0, MAX_WEIGHT, cost)
                check(end == 1, "An outcome was censored in the reported arm")
                landings[weight] += prob
            check(sum(landings.values()) == 1, "Missing work outcomes")
            all_words.append({str(w): str(prob) for w, prob in sorted(landings.items())})
        from_landings = [sum(F(MAX_WEIGHT-int(w), 2)*F(p) for w, p in d.items()) for d in all_words]
        check(from_landings == [0, 1, 1, held], "Wrong weight convention")
        panels[str(lam)] = {"weight_landing_half_gaps_by_word": all_words,
                           "compression_work_in_gaps": summarize(from_landings),
                           "product_control_work_means": [str(x) for x in control_means],
                           "native_singlet_control_gaps": "2",
                           "full_return_check": exhaustive_cycle(lam)}
    return panels


def run():
    source, graph, registry = histories()
    joint, controls, singlet, triplet, partners = word11_and_controls(registry[-1])
    return {"law": "Reciprocal Seam v3", "sphere_level": 1, "observers": 80,
            "seed": source["seed"], "native_material_and_journal_sha256": source["input_sha256"],
            "source_reader": source["source_word_reader"], "source_words": source["source_word_order"],
            "seam": list(SEAM), "word_11_birth_partners": partners, "terminal_loads_by_word": WORD_ORDER,
            "ensembles_per_16": [list(FAIR), list(CORRELATED)], "one_step_displacement": relocations(graph, registry),
            "existing_inverse_write_product_calibration": product_test(joint, controls),
            "alternative_two_position_work_meters": compression(joint, controls, singlet, triplet),
            "scope": "Exact finite simulated observer records and calculated work distributions. "
                     "Actuator positions are supplied settings. A physical volume change and its "
                     "coupling to resting v3 matter are unmeasured."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.verify:
        check(RESULT.read_text() == result, "Compression replay differs from the stored result")
        print("Verified all one-step routes, ordinary product predictions and three reversible actuators.")
    else:
        print(result, end="")

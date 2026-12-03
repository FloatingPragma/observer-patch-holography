"""Distinguish physical measurement order from the order of sealed record reads."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import permutations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np


OUT = Path(__file__).with_name("observer-order-suite.json")
SEED = 202612031922
STARTS_PER_BOOKING = 1 << 22
BITS = tuple(product((0, 1), repeat=3))
ORDERS = ("AB", "BA")
AXES = {"position": (F(0), F(1)), "tilted": (F(3, 5), F(4, 5)), "interference": (F(1), F(0))}
BOOKINGS = {
    "sharp": ("tilted", "sharp"),
    "unsharp": ("tilted", "unsharp"),
    "same_axis_control": ("position", "sharp"),
}


def projector(axis, sign):
    x, z = AXES[axis]
    return (((1 + sign*z)/2, sign*x/2), (sign*x/2, (1-sign*z)/2))


def exact_branch(first, second, arm, outcomes):
    """Rational products of the two Lüders operators and the held detector."""
    bits = dict(zip("ABW", outcomes, strict=True))
    b_axis, strength = BOOKINGS[arm]
    u, v = F(1), F(0)
    scale = 1
    for name in first+second+"W":
        axis = {"A": "position", "B": b_axis, "W": "interference"}[name]
        sign = 1 if bits[name] else -1
        (a, b), (c, d) = projector(axis, sign)
        if name != "W" and strength == "unsharp":
            # K = (I + P_outcome)/sqrt(5).
            a, d, scale = a+1, d+1, scale*5
        u, v = a*u+b*v, c*u+d*v
    return (u*u+v*v)/scale


def detector_gate(axis, sharp):
    """Independent construction using a fresh quantum pointer and a unitary."""
    x, z = (float(a) for a in AXES[axis])
    _, vectors = np.linalg.eigh(np.array([[z, x], [x, -z]]))
    U = np.zeros((4, 4))
    for column, sign in zip(vectors.T, (-1, 1), strict=True):
        p = (1-sign*(1 if sharp else .6))/2  # pointer basis state 0 = minus
        a, b = sqrt(p), sqrt(1-p)
        U += np.kron(np.outer(column, column), np.array([[a, -b], [b, a]]))
    np.testing.assert_allclose(U.T@U, np.eye(4), atol=1e-14)
    return U


def dilated_probabilities(order, arm):
    """Keep the entire pointer string coherent until the three record reads."""
    b_axis, strength = BOOKINGS[arm]
    gates = {a: detector_gate(axis, a == "W" or strength == "sharp")
             for a, axis in {"A": "position", "B": b_axis, "W": "interference"}.items()}
    # Tensor coordinates are system, A pointer, B pointer, held W pointer.
    psi = np.zeros((2, 2, 2, 2))
    psi[0, 0, 0, 0] = 1
    for name in order+"W":
        slot = "ABW".index(name)+1
        front = np.moveaxis(psi, slot, 1)
        after = (gates[name] @ front.reshape(4, 4)).reshape(front.shape)
        psi = np.moveaxis(after, 1, slot)
    return np.sum(psi**2, axis=0).ravel()


def seal(evidence):
    """A completed comparison, not a policy for conflicting native writes."""
    required = {"setting", "A", "B", "W"}
    inventory = {k: set() for k in required}
    for key, event in evidence:
        inventory[key].add(event)
    if any(len(v) > 1 for v in inventory.values()):
        return "conflict", None
    if any(not v for v in inventory.values()):
        return "incomplete", None
    setting = next(iter(inventory["setting"]))
    if any(next(iter(inventory[a]))[0] != (setting[1]+"W").index(a)
           for a in ("A", "B", "W")):
        return "conflict", None
    ordered = tuple((key, next(iter(inventory[key]))) for key in ("setting", "A", "B", "W"))
    return "completed", sha256(repr(ordered).encode()).hexdigest()


def replay_sealed():
    """Exhaustive finite replay on the four labelled facts of each trial."""
    cases = successes = reads = prefixes = 0
    for arm, order, bits in product(BOOKINGS, ORDERS, BITS):
        cases += 1
        facts = [("setting", (arm, order))]+[(a, ((order+"W").index(a), bit))
                                              for a,bit in zip("ABW",bits,strict=True)]
        agreed = seal(frozenset(facts))
        assert agreed[0] == "completed"
        for delivery in permutations(facts):
            left, right = frozenset(), frozenset()
            for i, fact in enumerate(delivery):
                if i % 2:
                    right = right.union({fact}).union({fact})
                else:
                    left = left.union({fact}).union({fact})
                if i < len(facts)-1:
                    assert seal(left | right)[0] == "incomplete"
                    prefixes += 1
            assert seal(left|right) == seal(right|left) == agreed
            successes += 1
        exposed = dict(facts)
        for sequence in permutations("ABW"):
            exchanged = {name: exposed[name] for name in sequence}
            assert seal(frozenset([facts[0], *exchanged.items()])) == agreed
            reads += 1
        # Conflicting copies are retained for comparison, not settled by
        # "last write wins". Reject the completed conflict in both orders.
        conflict = ("A", (facts[1][1][0], 1-bits[0]))
        assert seal(frozenset(facts+[conflict]))[0] == "conflict"
    return {"assigned_bit_patterns_and_settings":cases,
            "all_four_fact_delivery_orders_with_duplicate_delivery_each":successes,
            "unfinished_prefixes_not_labeled_consensus":prefixes,
            "sealed_three_outcome_query_orders":reads, "fully_received_conflicts_refused":cases}


def observer_forecasts(counts, probabilities):
    """Keep an observer's forecast conditional on only the receipts delivered."""
    result = []
    for a,b in product((None,0,1),repeat=2):
        match = [(i,w) for i,(x,z,w) in enumerate(BITS)
                 if (a is None or x==a) and (b is None or z==b)]
        exact_total = sum(probabilities[i] for i,_ in match)
        denominator = int(sum(counts[i] for i,_ in match))
        if exact_total == 0:
            assert denominator == 0
            continue
        exact = sum(probabilities[i] for i,w in match if w)/exact_total
        assert denominator > 0
        hit = int(sum(counts[i] for i,w in match if w))
        estimate = hit/denominator
        error = sqrt(log(2*54/.01)/(2*denominator))
        assert abs(estimate-float(exact)) <= error
        result.append({"received_before_held_comparison":{"A":a,"B":b},
                       "matched_starts":denominator,"held_X_plus_clicks":hit,
                       "empirical_rate":estimate,"exact_forecast_without_held_receipt":str(exact),
                       "forecast_comparison_ci99_family":[max(0,estimate-error),min(1,estimate+error)]})
    return result


def run():
    rng = np.random.default_rng(SEED)
    theory = {}
    rows = []
    # Book the audit of the final X recombination before opening any data.
    # Only the first two operations change order.
    for arm in BOOKINGS:
        theory[arm] = {}
        for order in ORDERS:
            precise = [exact_branch(*order, arm, bits) for bits in BITS]
            assert sum(precise) == 1 and min(precise) >= 0
            law = dilated_probabilities(order, arm)
            np.testing.assert_allclose(law, list(map(float, precise)), atol=2e-15)
            theory[arm][order] = precise
    # Randomly assign the booking of independent, identically prepared starts.
    booked = rng.multinomial(len(BOOKINGS)*2*STARTS_PER_BOOKING, np.ones(6)/6)
    eps = [sqrt(log(2*6/.01)/(2*int(n))) for n in booked]
    for i, (arm, order) in enumerate(product(BOOKINGS, ORDERS)):
        probs = dilated_probabilities(order, arm)
        counts = rng.multinomial(int(booked[i]),probs/probs.sum())
        held_plus = int(sum(c for c,bits in zip(counts,BITS,strict=True) if bits[2]))
        p = held_plus/int(booked[i])
        theo = sum(q for q,bits in zip(theory[arm][order],BITS,strict=True) if bits[2])
        assert abs(p-float(theo)) <= eps[i]
        rows.append({"head_menu":arm,"physical_order":order,"starts":int(booked[i]),
                     "counts_in_ABW_label_order":counts.tolist(), "held_X_plus_clicks":held_plus,
                     "held_X_plus_rate":p,"held_X_plus_rate_ci99_family":[p-eps[i],p+eps[i]],
                     "registered_exact_click_law_in_ABW_order":[str(x) for x in theory[arm][order]],
                     "registered_exact_held_X_plus_rate":str(theo),
                     "forecasts_from_only_available_pre_held_receipts":
                         observer_forecasts(counts,theory[arm][order])})
    comparisons = []
    for i, arm in enumerate(BOOKINGS):
        a,b = rows[2*i:2*i+2]
        err = eps[2*i]+eps[2*i+1]
        shift = a["held_X_plus_rate"]-b["held_X_plus_rate"]
        exact = F(a["registered_exact_held_X_plus_rate"])-F(b["registered_exact_held_X_plus_rate"])
        assert shift-err <= float(exact) <= shift+err
        comparisons.append({"head_menu":arm,"AB_minus_BA_held_X_click_rate":shift,
                            "simultaneous_99_interval":[shift-err,shift+err], "exact_difference":str(exact),
                            "observed_interval_excludes_zero":bool(abs(shift)>err)})
    return {"scope":"Commissioned two-mode Hilbert-space instrument and immutable record copying. No native spacetime, mass, or general repair-law confluence claim.",
            "seed":SEED,"allocation_plan":"balanced probabilities over six randomized physical bookings",
            "prepared_mode":"position plus","held_detector":"X recombination, not used to choose the first two heads",
            "axis_x_z":{k:[str(a) for a in v] for k,v in AXES.items()},
            "unsharp_strength":"3/5","ABW_outcome_labels":[list(x) for x in BITS],
            "independent_readout_model_match":"rational branch products and full four-qubit unitary with separate orthogonal pointers",
            "detector_receipts":rows,"physical_order_witnesses":comparisons,"sealed_record_replay":replay_sealed()}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    report = json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if args.verify:
        assert report == OUT.read_text()
        print("Verified the held detector order witnesses and every sealed delivery/query permutation.")
    else:
        OUT.write_text(report)

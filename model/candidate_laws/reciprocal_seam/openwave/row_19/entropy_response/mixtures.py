"""Compare opposite correlation changes on the same recorded v3 histories and apparatus."""
import argparse
import json
from fractions import Fraction
from math import fsum, isclose, log
from pathlib import Path

from ..connected_work import run as work_run


RESULT = Path(__file__).with_name("results.json")
HALF = Fraction(1, 2)
QUARTER = Fraction(1, 4)


def weights(words, agreement):
    return [agreement / 2 if x == y else (1 - agreement) / 2 for x, y in words]


def average(p, readings):
    return sum(prob * reading for prob, reading in zip(p, readings, strict=True))


def entropy(p):
    return -fsum(float(prob) * log(prob) for prob in p)


def run():
    work = work_run()
    words = work["source_words"]
    fields = ("reverse_stroke_cost_in_apparatus_gaps", "orthogonal_collar_cost_in_gaps",
              "undriven_site_assignment_in_gaps", "undriven_incident_bond_assignment_in_gaps")
    arms = {key: list(map(Fraction, work[key]["values_00_01_10_11"])) for key in fields}
    portfolios = []
    for q in (QUARTER, HALF, 1 - QUARTER):
        p = weights(words, q)
        if sum(p) != 1 or any(average(p, [word[i] for word in words]) != HALF for i in (0, 1)):
            raise ValueError("Portfolios must have equal observed single-bit marginals")
        portfolios.append({
            "agreement": str(q), "probabilities": list(map(str, p)),
            "joint_entropy_nats": entropy(p), "mutual_information_nats": 2 * log(2) - entropy(p),
            "mean_readings": {key: str(average(p, values)) for key, values in arms.items()},
        })
    low, mid, high = portfolios
    for key in arms:
        a, b, c = [Fraction(row["mean_readings"][key]) for row in portfolios]
        if a + c != 2 * b:
            raise ValueError("Fixed one-copy meter violated midpoint closure")
    drop = mid["joint_entropy_nats"] - low["joint_entropy_nats"]
    if (low["joint_entropy_nats"] != high["joint_entropy_nats"]
            or not isclose(drop, log(27 / 16) / 4, abs_tol=1e-15, rel_tol=0)
            or [row["mean_readings"][fields[0]] for row in portfolios] != ["1/32", "1/16", "3/32"]):
        raise ValueError("Mirrored entropy/work comparison failed")

    reference = weights(words, 1 - QUARTER)
    fixed_scores = [-log(f) for f in reference]
    controls = []
    for step in (Fraction(-1, 64), Fraction(1, 64)):
        p = weights(words, 1 - QUARTER + step)
        delta_k = fsum(float(f - r) * k for f, r, k in zip(p, reference, fixed_scores, strict=True))
        delta_h = entropy(p) - entropy(reference)
        divergence = fsum(float(f) * log(f / r) for f, r in zip(p, reference, strict=True))
        if (divergence <= 0 or not isclose(delta_k, -float(step) * log(3), abs_tol=1e-14)
                or not isclose(delta_k - delta_h, divergence, abs_tol=1e-14, rel_tol=0)):
            raise ValueError("First-variation control failed")
        controls.append({"agreement_step": str(step), "delta_entropy_nats": delta_h,
                         "delta_fixed_modular_score_nats": delta_k, "relative_entropy_nats": divergence})
    return {"law": work["law"], "sphere_observers": work["observers"],
            "primary_archive_sha256": work["native_receipt_sha256"], "source_reader": work["source_word_reader"],
            "decoded_words": words, "seam": work["candidate_seams"][0],
            "conditional_means_by_word": {key: list(map(str, values)) for key, values in arms.items()},
            "portfolios": portfolios, "entropy_drop_on_either_side_nats": drop,
            "correlated_reference_first_variation": controls,
            "scope": "Exact probability mixtures of four archived preparations. Work is in apparatus gaps. Logarithms are reported to floating-point precision."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        # Rationals and provenance compare exactly. Logarithms can differ in the last
        # bit across libm implementations; the replay checks their identities above.
        deposited = json.loads(RESULT.read_text())
        def matches(actual, expected):
            if isinstance(actual, float):
                return isinstance(expected, float) and isclose(actual, expected, rel_tol=0, abs_tol=1e-14)
            if isinstance(actual, dict):
                return actual.keys() == expected.keys() and all(matches(v, expected[k]) for k, v in actual.items())
            if isinstance(actual, list):
                return len(actual) == len(expected) and all(matches(a, b) for a, b in zip(actual, expected, strict=True))
            return actual == expected
        if not matches(result, deposited):
            raise SystemExit("The archived entropy comparison differs")
        print("Verified both directions of agreement change, four meters and the fixed-reference control.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))

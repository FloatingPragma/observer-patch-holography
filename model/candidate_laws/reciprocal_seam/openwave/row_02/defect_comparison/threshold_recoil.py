"""What can complete neutral thresholds identify, and how can a paired recoil split them?"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ..herald import require

HERE = Path(__file__).resolve().parent
ROW = HERE.parent
RESULT = HERE / "threshold-recoil.json"


def neutral_rows(q):
    # Fix an equal-footprint blank. Coordinate 0 is the vacancy and has energy zero.
    rows = set()
    by_size = []
    for n in range(1, 5):
        for word in combinations_with_replacement(range(1, 7), n):
            if sum(q[k] for k in word) == 0:
                rows.add(tuple(word.count(k) for k in range(1, 7)))
        matrix = sp.Matrix(sorted(rows))
        by_size.append({"at_most_stocks": n, "distinct_nonempty_neutral_compositions": len(rows),
                        "rank_in_six_nonvacancy_energies": matrix.rank()})
    null = matrix.nullspace()
    require(len(null) == 1 and matrix*sp.Matrix(q[1:]) == sp.zeros(len(rows), 1),
            "Neutral-threshold ambiguity differs from the electric-charge line")
    return by_size


def countermodels(q, prior, transfer):
    base = tuple(map(F, prior["work_completions_in_apparatus_gaps"][0]["vacuum_referenced_stock_energies"]))
    cases = []
    for shift in (F(0), F(1, 2)):
        energies = tuple(e + shift*value/3 for e, value in zip(base, q, strict=True))
        e_minus = energies[WEAK_DOWN]
        e_plus = energies[WEAK_UP] + sum(energies[1:4])
        source = energies[DOUBLE] + sum(energies[1:4])
        require(min(energies) >= 0 and source == 3 and e_minus + e_plus == 2, "Wrong reference")
        outputs = 0
        for left, right in product(range(7), repeat=2):
            for (_, _, a, b), amplitude in charged_write(left, right).items():
                require(amplitude != 0 and q[a]+q[b] == q[left]+q[right], "Unbalanced native write")
                require(energies[left]+energies[right]-energies[a]-energies[b]
                        == base[left]+base[right]-base[a]-base[b], "Changed repair work")
                outputs += 1
        held = 0
        for assay in transfer["results"]:
            if assay["meter"] == "site":
                stock = {"charged": WEAK_DOWN, "neutral": WEAK_UP, "empty": VACANT}[assay["final_receiver"]]
                bias = F(assay["destination_lower_bias_half_units"], 2) if stock == WEAK_DOWN else 0
                start = energies[stock] + energies[VACANT]
                stop = energies[VACANT] + energies[stock] + bias
                require(start - stop == F(assay["weight_gain_half_units"], 2), "Held weight mismatch")
                held += 1
        require(held == 9, "Missing held transfers")
        cases.append({"lambda_in_gaps_per_charge_unit": str(shift),
                      "rest_energies_above_vacancy_by_stock": list(map(str, energies)),
                      "source_above_empty": str(source), "negative_endpoint": str(e_minus),
                      "positive_comparator": str(e_plus), "total_threshold": str(e_minus+e_plus),
                      "formation_work": str(source-e_minus-e_plus),
                      "native_columns": 49, "nonzero_output_branches_checked": outputs,
                      "held_tagged_work_comparisons": held})
    return cases


def invert(t, k_minus, k_plus):
    require(t >= 0 and k_minus >= 0 and k_plus >= 0 and k_minus+k_plus > 0,
            "Recoil must supply a positive kinetic sum")
    return t*k_plus/(k_minus+k_plus) + (k_plus-k_minus)/2


def interval(t, a, b, read_error, momentum_square_error):
    # For positive gains, the equal-momentum inverse increases in T and k+,
    # and decreases in k-. A difference in (cp)^2 adds r/(2(k-+k+)).
    require(min(t, a, b) > read_error >= 0 and momentum_square_error >= 0, "Invalid control bounds")
    residual = momentum_square_error/(2*(a+b-2*read_error))
    return (invert(t-read_error, a+read_error, b-read_error) - residual,
            invert(t+read_error, a-read_error, b+read_error) + residual)


def split_controls(cases):
    readings = []
    for case in cases:
        e_minus, e_plus = F(case["negative_endpoint"]), F(case["positive_comparator"])
        t = e_minus + e_plus
        for k in (F(1), F(2)):
            # Solve energy conservation and equal/opposite recoil for each arm independently.
            a = k*(2*e_plus+k)/(2*(t+k))
            b = k*(2*e_minus+k)/(2*(t+k))
            require(a+b == k and a*(2*e_minus+a) == b*(2*e_plus+b),
                    "Opposite recoils fail the mass shell")
            recovered = invert(t, a, b)
            error = F(1, 100)
            limits = interval(t, a, b, error, error)
            require(recovered == e_minus and limits[0] <= e_minus <= limits[1], "Inverse failed")
            readings.append({"lambda": case["lambda_in_gaps_per_charge_unit"],
                             "total_kinetic_gaps": str(k), "negative_and_positive_kinetic_gaps": [str(a),str(b)],
                             "recovered_negative_rest_gaps": str(recovered),
                             "simultaneous_negative_rest_interval": list(map(str, limits))})
    require(all(F(readings[i+2]["simultaneous_negative_rest_interval"][1]) <
                F(readings[i]["simultaneous_negative_rest_interval"][0]) for i in range(2)),
            "The controls overlap at the specified resolution")
    return readings


def run():
    priors = [ROW / "neutral-pair-threshold.json", ROW / "transfer-weight.json", ROW / "recoil.json"]
    prior, transfer, marker = [json.loads(p.read_text()) for p in priors]
    q = tuple(prior["three_times_stock_charge"])
    require(q == (0, 1, 1, 1, 0, -3, -3), "The stock charge order changed")
    cases = countermodels(q, prior, transfer)
    births = [r["candidate_and_partner"] for r in prior["births"]]
    histories = marker["matched_source_histories"]
    require(births == [[r["candidate_offset"], r["herald_offset"]] for r in histories],
            "Recoil records belong to different formations")
    contacts = [c for r in histories for c in r["contacts"]]
    require(len(contacts) == 4 and all(c["peer_signed_X_contrast"] == 0 and
                                       c["signed_load_crossing"] == 0 for c in contacts) and
            marker["positive_control"]["receiver_signed_X_plus_after_swap"] != "0",
            "Free and driven marker records differ from the named Level 202 trial")
    return {"law": "Reciprocal Seam v3", "input_sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in priors},
            "registered_level_202_candidate_and_partner": births,
            "four_following_contacts_with_zero_signed_marker_delivery": len(contacts),
            "neutral_basis_composition_rank": neutral_rows(q),
            "remaining_additive_offset_direction_in_thirds_of_charge": q[1:],
            "neutral_threshold_countermodels_in_apparatus_gaps": cases,
            "two_body_recoil_calibration": split_controls(cases),
            "control_input_error_each_threshold_or_kinetic_read_gaps": "1/100",
            "control_bound_on_difference_of_squared_cp_in_gaps_squared": "1/100",
            "scope": "The rank exhausts additive, vacuum-subtracted, seven-stock energies on ideal neutral "
                     "product compositions through four stocks. Both energy assignments also predict every "
                     "total-charge-preserving work difference when the compensator is included. Kinetic "
                     "partitions are exact positive calibration examples. The archived births have an added "
                     "opposite-charge comparator and formation work, with no measured vacuum threshold, "
                     "free two-body recoil, or separately stopped kinetic energies."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().verify:
        require(result == RESULT.read_text(), "Threshold/recoil receipt differs")
        print("Verified neutral composition ranks, native work equivalence and both paired-recoil inversions.")
    else:
        RESULT.write_text(result)

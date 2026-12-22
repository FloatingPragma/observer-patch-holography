"""Exact sign and count records for a retained one-seam phase comparison."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
import json


SIGNS = (1, -1)
PORT_WORDS = tuple(product(range(6), repeat=2))


def clear_count(word):
    return sum(level < 3 for level in word)


def sign_paths(word, sign):
    """The two terms of the SWAP sign projector, omitting their common 1/2."""
    return (word, 1), (word[::-1], sign)


def return_probability(first_sign, count, final_sign, phased_endpoints):
    """Return the Laurent coefficients of the full record probability."""
    amplitudes = defaultdict(lambda: defaultdict(int))
    for word, first_weight in sign_paths((0, 3), first_sign):
        if clear_count(word) != count:
            continue
        power = sum(word[endpoint] < 3 for endpoint in phased_endpoints)
        for output, final_weight in sign_paths(word, final_sign):
            amplitudes[output][power] += first_weight * final_weight

    coefficients = defaultdict(Fraction)
    for terms in amplitudes.values():
        for power, weight in terms.items():
            for conjugate_power, conjugate_weight in terms.items():
                coefficients[power - conjugate_power] += Fraction(weight * conjugate_weight, 16)
    return {power: coefficient for power, coefficient in sorted(coefficients.items()) if coefficient}


def certify():
    controls = {
        "common_traceless": (),
        "common_full": (0, 1),
        "full_on_first_endpoint_only": (0,),
    }
    records = []
    branch_ranks = []
    for first_sign, count in product(SIGNS, range(3)):
        # Tr(C_count Π_sign) is the rank of the commuting product projector.
        trace_twice = sum(
            weight
            for word in PORT_WORDS
            if clear_count(word) == count
            for output, weight in sign_paths(word, first_sign)
            if output == word
        )
        rank = Fraction(trace_twice, 2)
        expected_ranks = (6, 9, 6) if first_sign == 1 else (3, 9, 3)
        assert rank == expected_ranks[count]
        branch_ranks.append({"first_sign": first_sign, "clear_count": count, "rank": int(rank)})

        for final_sign in SIGNS:
            probabilities = {
                name: return_probability(first_sign, count, final_sign, endpoints)
                for name, endpoints in controls.items()
            }
            if count == 1:
                cross_term = Fraction(first_sign * final_sign, 8)
                expected_asymmetric = {-1: cross_term, 0: Fraction(1, 4), 1: cross_term}
            else:
                expected_asymmetric = {}
            expected_common = {0: Fraction(1, 2)} if count == 1 and first_sign == final_sign else {}
            assert probabilities["common_traceless"] == probabilities["common_full"] == expected_common
            assert probabilities["full_on_first_endpoint_only"] == expected_asymmetric
            records.append({
                "first_sign": first_sign,
                "clear_count": count,
                "final_sign": final_sign,
                **{
                    name: {str(power): str(value) for power, value in terms.items()}
                    for name, terms in probabilities.items()
                },
            })
    assert sum(branch["rank"] for branch in branch_ranks) == len(PORT_WORDS)
    for name in controls:
        total = defaultdict(Fraction)
        for record in records:
            for power, coefficient in record[name].items():
                total[power] += Fraction(coefficient)
        assert {power: value for power, value in total.items() if value} == {"0": 1}
    return {"probe": [0, 3], "sign_and_count_branch_ranks": branch_ranks, "records": records}


if __name__ == "__main__":
    print(json.dumps(certify(), indent=2))

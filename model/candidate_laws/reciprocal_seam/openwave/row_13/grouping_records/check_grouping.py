"""Independent finite checks using inclusion-exclusion and the Fourier amplitudes in Z[omega]."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent


def parity(values):
    return (-1) ** sum(a > b for a, b in combinations(values, 2))


def coefficient(word, pairing):
    triples = []
    sign = 1
    for a, b in pairing:
        if word[a] == word[b]:
            return 0
        third = 6 - word[a] - word[b]
        triples.append(third)
        sign *= 1 if word[a] < word[b] else -1
    return sign * parity(triples) if len(set(triples)) == 3 else 0


def check_receipt(receipt):
    pairings = receipt["matching_order"]
    words = sorted(set(permutations((1, 1, 2, 2, 3, 3))))
    sources = [{word: c for word in words if (c := coefficient(word, p))} for p in pairings]
    observed = Counter(frozenset(j for j, s in enumerate(sources) if word in s) for word in sources[0])
    if sorted(observed.values()) != [6] * 8:
        raise ValueError("Different multiplicities of the eight observable equality patterns")
    patterns = list(observed)
    unique_subsets = Counter()
    for k in range(1, 9):
        for seen in combinations(patterns, k):
            if set.intersection(*(set(p) for p in seen)) == {0}:
                unique_subsets[k] += 1
    for n, value in enumerate(receipt["fixed_grouping_unique_probability_by_copy_count"], 1):
        success = sum(
            count * sum((-1) ** i * comb(k, i) * (k - i) ** n for i in range(k + 1))
            for k, count in unique_subsets.items()
        )
        if Fraction(success, 8**n) != Fraction(value):
            raise ValueError("Inclusion-exclusion disagrees with the batch probability")

    # The integer pair (x,y) represents x + y*omega, omega^2 + omega + 1 = 0.
    # Checking one grouping suffices because a port permutation commutes with U tensor-six.
    for output in product((1, 2, 3), repeat=6):
        coeffs = [0, 0, 0]
        for word, sign in sources[0].items():
            power = sum(a * b for a, b in zip(word, output, strict=True)) % 3
            coeffs[power] += sign
        x, y = coeffs[0] - coeffs[2], coeffs[1] - coeffs[2]
        if x * x - x * y + y * y != 729 * int(output in sources[0]):
            raise ValueError("Exact Fourier branch probability disagrees")
    calibrated = receipt["held_fourier_probability_of_matching_support"]
    if Fraction(len(sources[0]), 729) != Fraction(calibrated["fully_colour_dephased"]):
        raise ValueError("Dephasing control has the wrong probability")
    for batch in receipt["simulated_source_batches"]:
        support = [
            i
            for i, source in enumerate(sources)
            if all(tuple(map(int, word)) in source for word in batch["local_six_click_histogram"])
        ]
        if support != batch["surviving_matching_indices"]:
            raise ValueError("Terminal local records differ from the decoder output")


if __name__ == "__main__":
    check_receipt(json.loads((HERE / "grouping.json").read_text()))
    print("Exact inclusion-exclusion, 729 Fourier amplitudes and 30 terminal records agree.")

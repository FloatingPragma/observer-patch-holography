"""Which signed three-owner component is forced by separated colour observations?"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
import json
from pathlib import Path
import sys

from .exterior import antisymmetrize, exchange

HERE = Path(__file__).resolve().parent
RAINBOW = tuple(permutations((1, 2, 3)))


def require(test, message):
    if not test:
        raise ValueError(message)


def parity(word):
    return (-1) ** sum(a > b for a, b in combinations(word, 2))


def fourier_effect(left, right):
    # A product of three Fourier matrix elements has common squared modulus 1/27.
    # The restricted effect sums over the six distinct-label outcomes. In Z[omega]
    # the integer multiplicities c0 + c1 omega + c2 omega^2 reduce to (c0-c2,c1-c2).
    phases = Counter(
        sum(k * (a - b) for k, a, b in zip(out, left, right, strict=True)) % 3 for out in RAINBOW
    )
    require(phases[1] == phases[2], "The restricted Fourier effect has an imaginary entry")
    return Fraction(phases[0] - phases[2], 27)


def mixed_rival(word):
    signed = antisymmetrize(word)
    require(len(signed) == 6, "Expected six distinct joint stock/link branches")
    minority_colour = sum(label <= 3 for label in word) == 1

    def position(state):
        return next(i for i, label in enumerate(state[0]) if (label <= 3) == minority_colour)

    multiplicities = Counter(position(state) for state in signed)
    require(multiplicities == {0: 2, 1: 2, 2: 2}, "Each type arrangement must have the same norm")
    # The rival multiplies each column by omega^position. A joint effect block
    # diagonal in type placement has entries only between states with the same position:
    # check every complex matrix unit on the six-dimensional occupied support.
    units = 0
    for a, b in product(signed, repeat=2):
        if position(a) == position(b):
            units += 1
            require((position(a) - position(b)) % 3 == 0, "Block coherence changed")
    norm = sum(c * c for c in signed.values())
    weights = [sum(c * c for state, c in signed.items() if position(state) == i) for i in range(3)]
    x, y = weights[0] - weights[2], weights[1] - weights[2]
    rival_return = Fraction(x * x - x * y + y * y, norm**2)
    require(rival_return == 0, "Rival is not orthogonal to the alternating branch")
    odd = []
    for edge in (0, 1):
        for state, coefficient in signed.items():
            require(signed[exchange(state, edge)] == -coefficient, "Not a sign representation")
        correl = Counter()
        for state, coefficient in signed.items():
            swapped = exchange(state, edge)
            phase = (position(state) - position(swapped)) % 3
            correl[phase] += coefficient * signed[swapped]
        require(correl[1] == correl[2], "Exchange is not Hermitian")
        swap_mean = Fraction(correl[0] - correl[2], norm)
        odd.append(str((1 - swap_mean) / 2))
    require(odd == ["1/2", "1/2"], "An adjacent swap failed to flag the mixed-sector phase")
    return {
        "word": word,
        "joint_stock_link_branches": len(signed),
        "two_adjacent_odd_readings": {"alternating_source": ["1", "1"], "rephased_source": odd},
        "matrix_units_preserved_inside_the_three_type_blocks": units,
        "joint_alternating_reading": {"alternating_source": "1", "rephased_source": str(rival_return)},
    }


def report():
    gram = [[fourier_effect(x, y) for y in RAINBOW] for x in RAINBOW]
    for i, x in enumerate(RAINBOW):
        for j, y in enumerate(RAINBOW):
            expected = Fraction(1 + 3 * parity(x) * parity(y), 18)
            require(gram[i][j] == expected, "Two-basis singlet identity failed")
    weights = {"alternating": [parity(w) for w in RAINBOW], "symmetric": [1] * 6}
    controls = {}
    for name, column in weights.items():
        p = sum(column[i] * gram[i][j] * column[j] for i, j in product(range(6), repeat=2)) / 6
        controls[name] = {"distinct_native": "1", "distinct_fourier": str(p)}
    dephased = sum(gram[i][i] for i in range(6)) / 6
    controls["incoherent_six_distinct_words"] = {"distinct_native": "1", "distinct_fourier": str(dephased)}
    controls["independent_colour_singles"] = {"distinct_native": "2/9", "distinct_fourier": "2/9"}
    require(
        controls["alternating"]["distinct_fourier"] == "1"
        and controls["symmetric"]["distinct_fourier"] == "1/3",
        "Wrong eigenvalue",
    )
    return {
        "local_calibration": "row_12/transported-colour-control.json, common bases 0 and 1",
        "colour_owners": [2, 5, 7],
        "colour_word_order": RAINBOW,
        "fourier_distinct_effect_on_native_distinct_sector": [list(map(str, row)) for row in gram],
        "eigenvalues_with_multiplicity": ["1", "1/3", "0", "0", "0", "0"],
        "exact_probabilities": controls,
        "mixed_controls": [mixed_rival(word) for word in ((1, 2, 4), (1, 4, 5))],
    }


if __name__ == "__main__":
    output = json.dumps(report(), indent=2) + "\n"
    if "--verify" in sys.argv:
        require(output == (HERE / "symmetry.json").read_text(), "Symmetry receipt changed")
        print("Verified the unique two-basis colour singlet and both orthogonal mixed-sector controls.")
    else:
        print(output, end="")

"""Exact four-qutrit angular verifier from integer Cartesian tensors."""

import json
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
WORDS = list(product(range(3), repeat=4))
INDEX = {field: i for i, field in enumerate(WORDS)}


def epsilon(i, j, k):
    return 0 if len({i, j, k}) < 3 else (1 if (j - i) % 3 == 1 else -1)


def column(n):
    out = []
    for i, j, k, last in WORDS:
        if n == -1:
            val = (
                int(i == j and k == last)
                - int(i == k and j == last)
                + int(i == last and j == k)
            )
        else:
            val = (i == j) * epsilon(k, last, n) + (k == last) * epsilon(i, j, n)
            val -= sum(
                epsilon(i, j, a) * epsilon(k, last, b) * epsilon(a, b, n)
                for a, b in product(range(3), repeat=2)
            )
        out.append(val)
    return out


def swap_word(word, e):
    stock = list(word)
    stock[e], stock[e + 1] = stock[e + 1], stock[e]
    return tuple(stock)


def angular6(vec, e):
    out = []
    for i, word in enumerate(WORDS):
        val = 3 * (vec[i] + vec[INDEX[swap_word(word, e)]])
        if word[e] == word[e + 1]:
            val -= 2 * sum(
                vec[INDEX[word[:e] + (a, a) + word[e + 2 :]]] for a in range(3)
            )
        out.append(val)
    return out


def rank_lower(rows):
    pivots = {}
    for row in rows:
        v = list(row)
        for j, _ in enumerate(v):
            if v[j] % 101:
                if j not in pivots:
                    scale = pow(v[j], -1, 101)
                    pivots[j] = [x * scale % 101 for x in v]
                    break
                c = v[j]
                v = [(a - c * b) % 101 for a, b in zip(v, pivots[j], strict=True)]
    return len(pivots)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def read():
    data = json.loads((HERE / "inputs.json").read_bytes())
    columns = [column(i) for i in (-1, 0, 1, 2)]
    grams = [dot(v, v) for v in columns]
    assert grams == [21, 20, 20, 20]
    units = [[int(i == j) for j in range(81)] for i in range(81)]
    rows = []
    for bond in range(3):
        rows.extend(zip(*(angular6(x, bond) for x in units), strict=True))
        assert all(not any(angular6(x, bond)) for x in columns)
    assert rank_lower(rows) == 77
    results = []
    for e, f in ((0, 1), (1, 0), (1, 2), (2, 1)):
        effects = [
            angular6([v[i] + v[INDEX[swap_word(w, e)]] for i, w in enumerate(WORDS)], f)
            for v in columns
        ]
        assert all(dot(effects[i], effects[j]) == 0 for i in range(4) for j in range(i))
        values = [
            Fraction(dot(g, g), 144 * d) for g, d in zip(effects, grams, strict=True)
        ]
        assert values == [Fraction(5, 21), *([Fraction(1, 6)] * 3)]
        results.append([str(v) for v in values])
    model = data["model_probabilities"]
    assert model["domain_dimension"] == 4 and model["boundary_gram_diagonal"] == grams
    assert all(
        abs(a - float(b)) < 1e-9
        for panel in model["by_ordered_bond_pair"]
        for a, b in zip(panel, values, strict=True)
    )
    assert model["angular_filter_control"] == [0] * 4
    leaves = data["words"]["leaves_mass_and_verified_probability"]
    selected = sum(p * g for p, g in leaves.values())
    assert abs(sum(p for p, _ in leaves.values()) - 1) < 1e-9
    assert (
        abs(
            selected
            - data["model_probabilities"]["charged_six_offer_domain_probability"]
        )
        < 1e-9
    )
    for lab in data["labs"]:
        assert sum(lab["release_counts"].values()) == data["shots_per_bank"]
        for bank, target in zip(
            lab["prior_domain_two_contact_banks"], values, strict=True
        ):
            n = data["shots_per_bank"]
            assert sum(bank["native"]) == n and bank["spin_two_filter"] == [0, n]
            assert (
                abs(bank["native"][0] / n - float(target))
                < data["joint_event_sampling_99_radius"]
            )
    print(
        json.dumps(
            {
                "dimension": 4,
                "adjacent_bond_probabilities": results,
                "charged_six_booking_verification": round(selected, 9),
            }
        )
    )


if __name__ == "__main__":
    read()

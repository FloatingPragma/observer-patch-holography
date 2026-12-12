"""Independent combinatorial checks on the two-panel bound and products."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from math import comb

import pytest
from sympy import Matrix

from model.candidate_laws.reciprocal_seam.openwave.row_19.source_inference import loads


def test_recorded_prices():
    data = loads.run()
    assert json.loads((loads.HERE / "receipt.json").read_text()) == data
    for panel in data["single_panel_loads_4_to_8"]:
        second = sum(n * k * k for k, n in enumerate(panel["counts"], start=-2))
        assert Q(second, 132) == Q(panel["variance"])
        assert 2 * Q(panel["slope_bits"]) + Q(panel["variance"]) == Q(19, 66)


def test_exact_single_stock_constraints():
    # Independent support from explicit sharp priors on the book.
    # Require both intended double/vacancy pairs and quiet precursor visits.
    words = []
    for u, v in product((0, 6), repeat=2):
        for a, b in product(range(7), repeat=2):
            if a not in (6 - u, 6 - v) and b != 6 - u:
                words.append((u, 6 - u, a, v, 6 - v, b))
    assert sorted(words) == loads.accepted()[0]
    groups = defaultdict(list)
    for x, y in product(words, repeat=2):
        guards = (x[2], x[5], y[2], y[5])
        charges = tuple(loads.CHARGE_THIRDS[i] for i in x + y)
        groups[charges, sum(map(loads.load, x + y))].append(guards)
    # Price functions that equal a sum of separate stock prices have
    # zero projection on the allowable changes. Cache identical tables.
    ranks = {}
    count = cap = 0
    for table in groups.values():
        key = tuple(table)
        if key not in ranks:
            design = Matrix(
                [
                    [int(w[i] == v) for w in table]
                    for i in range(4)
                    for v in sorted({w[i] for w in table})
                ]
            )
            for form in ((1, 0), (0, 1), (1, 1)):
                price = Matrix(
                    [
                        [
                            sum(
                                k * (loads.load(w[a]) - loads.load(w[b])) ** 2
                                for k, (a, b) in zip(
                                    form, ((0, 1), (2, 3)), strict=True
                                )
                            )
                            for w in table
                        ]
                    ]
                )
                sensitive = any(price * z != Matrix([[0]]) for z in design.nullspace())
                assert ranks.setdefault(key, sensitive) == sensitive
        if ranks[key]:
            count += 1
            parity = Counter((w[0] != w[1], w[2] != w[3]) for w in table)
            # The sum of the two squared differences divided by two
            # equals one in the unlike group, zero in the like group.
            assert parity == {(True, True): 4, (False, False): 2}
            cap += min(parity.values())
    assert len(groups) == 2592 and count == 4
    assert Q(cap, len(words) ** 2) == Q(1, 2178)


def test_majority_and_invalid_sector():
    for n in range(1, 100):
        expected = Q(sum(comb(n, k) * abs(n - 2 * k) for k in range(n + 1)), 2**n)
        assert expected == loads.majority(n)
    with pytest.raises(ValueError, match="Incomplete six-word sector"):
        loads.fair_vote([(0, 1, 0, 1), (1, 0, 1, 0)])
    with pytest.raises(ValueError, match="Unmatched total"):
        loads.fair_vote([(0, 1, 0, 1), (1, 0, 1, 1)])

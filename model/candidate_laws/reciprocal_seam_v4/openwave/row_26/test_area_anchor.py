"""Independent colour contractions, union identities and the held control."""

from fractions import Fraction as F
from itertools import combinations
import json

import sympy as sp

from . import area_anchor as a
from . import three_balance as t


def test_pair_and_triple_effects_on_every_singlet():
    # Exact matrices on the ten spanning columns, including all cross terms.
    cols = t.ensembles()[0][0]
    gram = cols.T * cols
    repeated = {}
    for i, j in a.PAIRS:
        same = cols[[k for k, w in enumerate(t.pair.WORDS) if w[i] == w[j]], :]
        repeated[i, j] = same.T * same
        odd = (cols - t.pair.swap(cols, i, j)) / 2
        assert odd.T * odd == gram - 2 * repeated[i, j]
    hit_rows = []
    for k, sites in enumerate(a.HALVES):
        # The determinant on a half forces its complement's determinant.
        target = t.pair.initial(sites)
        assert cols[:, k] == target and target.dot(target) == 36
        det = cols.T * target * target.T * cols / 36
        event = sum((repeated[ij] for ij in combinations(sites, 2)), sp.zeros(10))
        assert 3 * (gram - det) == 4 * event
        hit_rows.append(event.diagonal() / 36)
    rates = sp.Matrix.vstack(*hit_rows)
    assert rates == sp.Rational(2, 3) * (sp.ones(10) - sp.eye(10))
    assert (rates[:, 1:] - rates[:, 0] * sp.ones(1, 9)).rank() == 9


def test_each_interface_cancels_in_three_region_contrast():
    # Include outside cell 6. No restriction on which pieces touch.
    for i, j in combinations(range(7), 2):
        for triple in a.HALVES:

            def area(k):
                return sum((i in s) != (j in s) for s in combinations(triple, k))

            assert area(3) - area(2) + area(1) == 0


def test_forecasts_and_resolution():
    result = a.report()
    assert result == json.loads(a.OUT.read_bytes())
    for name, change in (("steady", F(-2, 51)), ("held", F(7, 324))):
        row = result[name]["012"]
        assert F(row["repeat_change"]) == change
        assert F(row["edge_bits"]) == 2 * F(row["cut_bits"]) == 4 * change
        assert abs(change) > 4 * F(5, 1000)
    held = json.loads(a.OUT.with_name("held_pressure.json").read_bytes())
    first, _, last = held["arms"]
    assert F(first["determinant"]) - F(last["determinant"]) == F(7, 243)
    for i, j, k in zip(held["pair_order"], first["equal"], last["equal"], strict=True):
        if int(i[1]) - int(i[0]) == 1:
            assert j == k

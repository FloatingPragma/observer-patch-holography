from copy import deepcopy
from fractions import Fraction as Q

import pytest

from tools.strict_json import load
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_26.material_equivalence import position_forces as forces


def test_complete_deposit():
    assert matches(forces.OUTPUT, forces.experiment())


def test_a_failure_contrast_cannot_be_renormalized_away():
    panel = load(forces.OUTPUT)["panels"]["native"]["records"]["0,4"]
    arms = [[[Q(p) for p in row] for row in arm]
            for arm in panel["phase_reversed_probabilities_second_derivative"]]
    changed = deepcopy(arms)
    changed[1][0][6] += Q(1, 2000)
    changed[1][0][0] -= Q(1, 2000)
    with pytest.raises(ValueError, match="diagonal position potential"):
        forces.gradients(changed)


def test_finite_position_records_exclude_the_opposite_sign():
    finite = load(forces.OUTPUT)["finite_releases"]
    unit = finite["probability_denominator"]
    t, half = map(Q, finite["booked_exposures"])
    for pair, sign in (("0,4", 1), ("4,0", -1)):
        # A distinct inverse uses interval endpoints with no access to the
        # operator matrices or the zero-exposure derivatives.
        slopes = []
        for i, clock in enumerate((t, half)):
            lo, hi = Q(0), Q(0)
            for record in finite["coherent_launches"][pair]:
                if record["start_edge"] != 0:
                    continue
                p, q = (Q(v, unit) for v in record["right_receiver_probability_bounds"][i])
                direction = (1 if record["guard"] == 4 else -1)*record["phase"]
                lo += min(direction*p, direction*q)
                hi += max(direction*p, direction*q)
            slopes.append([2*lo/clock**2, 2*hi/clock**2])
        error = 4*162**6*t**4/864
        lower = (4*slopes[1][0]-slopes[0][1])/3-error
        upper = (4*slopes[1][1]-slopes[0][0])/3+error
        assert lower < 17*sign < upper and upper-lower < Q(1,5)

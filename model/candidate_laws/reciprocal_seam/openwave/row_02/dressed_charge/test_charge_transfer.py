"""Checks of the strict two-branch energy comparison."""

import json
from math import pi, sin

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    conjugate, counter, echo, pair,
)


@pytest.mark.parametrize("gain,key", [(1., "unit_gain"), (.5, "half_gain")])
def test_stationary_gap_and_opposite_load_comparison(gain, key):
    a = pair.run(gain)
    echo.verify(a, json.loads(pair.RECEIPT.read_bytes())[key])
    b = pair.run(gain, degree=7)
    assert abs(a["reference"]-b["reference"]) < b["residual"] + a["residual"]
    assert a["residual"] < 1e-10
    assert a["pair_minus_reference"] - a["all_single_gap"] == 16.
    assert a["second_lower"] > .939
    assert a["joint_ground_probability_from_even_pair"] > .024
    assert a["comparison"]["other_weight_bound"] < .06
    assert a["comparison"]["predictions"][2]["interval"][1] < .054


def test_route_from_rational_field_records_and_uniform_alias_allowance():
    theta, _, r, s = counter.input_fields()
    _, edges, angle, kicks, field = pair.geometry()
    source = json.loads(conjugate.RECEIPT.read_bytes())
    assert sorted(source["colours"]) == [[1557800000+i, j] for i, j in
                                         zip(pair.SUPPORT, (1, 2, 3, 2, 3, 1))]
    np.testing.assert_allclose(theta, angle)
    for z, word in ((r, pair.REFERENCE), (s, pair.CHARGED)):
        from_terms = pair.clearing(edges, angle, kicks, field, word)
        # Two diagonalizations can choose opposite real signs per mode.
        np.testing.assert_allclose(z**2, from_terms**2, atol=1e-14)
    v, centers = pair.centered_reference(edges, kicks, field)
    nu = theta/pair.H
    assert .46 < min(v) < np.mean(v+centers**2 @ nu) < .49
    assert min(v) - max(centers**2 @ nu) + .5 > .939
    assert .939 - (313/306-1/8) > .04
    assert (71/153+1 + nu @ abs(r)**2)**2 + (nu**2) @ abs(r)**2 + .5 < 6.24
    assert np.vdot(s, s).real < .036
    alias = 313/306 - 1 + 6*pi - .04
    assert .036 + 6.24/alias**2 + (counter.PERIODS*sin(.04/6))**-2 < counter.OTHER


def test_charging_energy_and_sector_identity():
    _, _, _, _, field = pair.geometry()
    negative = field(pair.CHARGED)
    opposite = field((4, 4, 5, 5))
    background = (negative+opposite)/2
    dipole = (negative-opposite)/2
    np.testing.assert_allclose(background @ dipole, 0, atol=1e-13)
    np.testing.assert_allclose([background @ background/36, dipole @ dipole/36],
                               [13/36, 45/68], atol=1e-13)
    np.testing.assert_array_equal(field(pair.PAIR), negative)
    # Any assignment scalar on the weak doublet gives two such readings on
    # each side, even when both individual electric readings have changed.
    for word in (pair.REFERENCE, pair.CHARGED):
        assert word.count(4) == word.count(5) == 2
        assert all(label in (4, 5) for label in word)


def test_counter_uses_records_and_retains_larger_excited_peak():
    scans = json.loads(counter.RECEIPT.read_bytes())
    solved = json.loads(pair.RECEIPT.read_bytes())
    for name in ("unit", "half"):
        lo, hi = scans[name]["interval"]
        assert lo < solved[name+"_gain"]["all_single_gap"] < hi
        assert hi-lo < .001
    assert scans["unit"]["interval"][1] < scans["half"]["interval"][0]
    assert scans["half"]["unrestricted_peak"] < .07
    assert scans["half"]["unrestricted_maximum"] > scans["half"]["selected_maximum"]
    assert scans["phase_erased"]["interval"] is None


def test_counter_synthetic_line_and_erased_control():
    # Deliberately off both source lines. Give all four analyzers the same
    # nontrivial return baseline and recover only their coherent part.
    n = np.arange(counter.PERIODS)
    a, b = np.exp(-1j*n*.17), np.exp(-1j*n*(.17+.713/3))
    lo, hi = counter.read(counter.acquire(a, b, 4701))["interval"]
    assert lo < .713 < hi
    assert counter.read(counter.acquire(a, b, 4702, False))["interval"] is None
